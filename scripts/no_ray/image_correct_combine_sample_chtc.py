
import json
import os
import warnings
import sys
import numpy as np

import h5py

import hytools as ht
from hytools.io.envi import *
from hytools.brdf import calc_flex_single_post   
from hytools.glint import set_glint_parameters
from hytools.masks import mask_create

warnings.filterwarnings("ignore")
np.seterr(divide='ignore', invalid='ignore')

def main():

    config_file = sys.argv[1]
    sample_folder = sys.argv[2]
    load_reflectance_mode = int(sys.argv[3])

    if not load_reflectance_mode in [1,0]:
        print("Please set the mode for loading H5 reflectance (0-Whole;1-By Band)")
        return

    if len(sys.argv)>4:
        bool_recalculate_ndi = int(sys.argv[4])
        if not bool_recalculate_ndi in [1,0]:
            print("Please set the mode for calculating NDVI mode (4th parameter: 0-Use existing NDVI in H5;1-Recalculate NDVI)")
            return
        bool_recalculate_ndi = bool(bool_recalculate_ndi)
    else:
        bool_recalculate_ndi = True

    with open(config_file, 'r') as outfile:
        config_dict = json.load(outfile)

    images = config_dict["input_files"]
    brdf_dict = config_dict['brdf']

    config_dict["export"]['output_dir'] = sample_folder

    sample_h5_list = []
    for image in images:
        #tmp_file_name = f"{sample_folder}/{os.path.splitext(os.path.basename(image))[0]}_prebrdf_sample.h5"
        tmp_file_name = f"{sample_folder}/{os.path.splitext(os.path.basename(image))[0]}_prebrdf_sample_v0.h5"

        if os.path.exists(tmp_file_name):
            sample_h5_list+=[tmp_file_name]

    sample_dict = load_sample_h5(sample_h5_list,load_reflectance_mode,bool_recalculate_ndi)

    if isinstance(brdf_dict['solar_zn_type'],str):
        if brdf_dict['solar_zn_type'] == 'scene':
            brdf_dict["solar_zn_norm_radians"]=float(sample_dict['mean_solar_zn'])
            print("Scene average solar zenith angle : %s degrees" % round(np.degrees(brdf_dict["solar_zn_norm_radians"]),3))
        elif isinstance(brdf_dict['solar_zn_type'],float):
            brdf_dict["solar_zn_norm_radians"]=brdf_dict['solar_zn_type']
        else:
            print('Unrecognized solar zenith angle normalization')


    calc_flex_single_post(sample_dict,brdf_dict,load_reflectance_mode)

    if config_dict['export']['coeffs'] and len(config_dict["corrections"]) > 0:
        print("Exporting correction coefficients.")
        export_coeffs_brdf(sample_dict,config_dict['export'],images)



def load_sample_h5(h5_file_list,load_reflectance_mode,bool_recalculate_ndi):
    '''Load information from H5 files, and return a dictionary with all the info needed.
    '''

    combine_refl = []
    combine_kernel = []
    solar_zn_list = []
    ndi_list = []

    bad_bands=None #get from the 1st image

    for i_order, h5name in enumerate(h5_file_list):
        h5_obj = h5py.File(h5name, "r")
        wavelist = h5_obj["wavelengths"][()]
        set_solar_zn = h5_obj["kernels_samples"].attrs['set_solar_zn']
        refl_samples = h5_obj["reflectance_samples"][()]
        kernel_samples = h5_obj["kernels_samples"][()]


        if bool_recalculate_ndi:
        #method 1 ndvi after topo corr
            sample_nir=refl_samples[:,get_wave(850,wavelist)]
            sample_red=refl_samples[:,get_wave(660,wavelist)]
            sample_ndi = (sample_nir-sample_red)/(sample_nir+sample_red)
        else:
        # method 2 ndvi without topo corr
            sample_ndi = h5_obj["ndvi_samples"][()]

        if i_order==0:
            bad_bands = h5_obj["bad_bands"][()]

        h5_obj.close()

        ndi_list+=[sample_ndi]

        if load_reflectance_mode==0:
            combine_refl+=[refl_samples]
            refl_samples=None
        else:
            combine_refl+=[[h5name]]

        solar_zn_list+=[set_solar_zn]
        combine_kernel+=[kernel_samples]

    return {
        "kernels_samples":np.concatenate(combine_kernel,axis=0),
        "reflectance_samples":np.concatenate(combine_refl,axis=0),
        "ndi_samples":np.concatenate(ndi_list),
        "bool_recalculate_ndi":bool_recalculate_ndi,
        "mean_solar_zn": np.array(solar_zn_list).mean(),
        "bad_bands":bad_bands,
    }


def export_coeffs_brdf(data_dict,export_dict,images):
    '''Export correction coefficients to file.
    '''

    for image in images:
        coeff_file = export_dict['output_dir']
        coeff_file = os.path.join(coeff_file,os.path.splitext(os.path.basename(image))[0] + "_%s_coeffs_%s_chtc_v0_%s.json" % ("brdf",export_dict["suffix"],data_dict['brdf_dict']["kernels_fit_type"]))
        print(f"export {coeff_file}...")
        with open(coeff_file, 'w') as outfile:
            corr_dict = data_dict['brdf_dict']  #hy_obj.brdf
            json.dump(corr_dict,outfile)

def get_wave(wave,wavelengths):
    """Return the band image corresponding to the input wavelength.
    If not an exact match the closest wavelength will be returned.
    Args:
        wave (float): Wavelength in image units.
        wavelengths (list): Wavelength list

    Returns:
        band index 0-based.

    """

    if (wave  > wavelengths.max()) | (wave  < wavelengths.min()):
        print("Input wavelength outside wavelength range!")
        band_ind = None
    else:
        band_ind = np.argmin(np.abs(wavelengths - wave))
    return band_ind

if __name__== "__main__":
    main()
