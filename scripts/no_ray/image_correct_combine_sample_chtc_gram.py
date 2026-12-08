

import json
import os
import warnings
import sys
import numpy as np
import glob

import h5py

import hytools as ht
from hytools.io.envi import *
from hytools.brdf import calc_flex_single_post, estimate_bin_by_var
from hytools.glint import set_glint_parameters
from hytools.masks import mask_create

warnings.filterwarnings("ignore")
np.seterr(divide='ignore', invalid='ignore')

def main():

    config_file = sys.argv[1]
    sample_folder = sys.argv[2]
    load_band_mode = int(sys.argv[3])
    phase = int(sys.argv[4]) # 1 - for merging ndvi; 2 - for merging gram matrix

    if not load_band_mode in [1,0]:
        print("Please set the mode for loading H5 gram matrix (0-Whole;1-By Band)")
        return

    with open(config_file, 'r') as outfile:
        config_dict = json.load(outfile)

    images = config_dict["input_files"]
    brdf_dict = config_dict['brdf']

    config_dict["export"]['output_dir'] = sample_folder 

    

    if phase==1:

        sample_h5_list = []

        for image in images:
            print(image)

            print(f"{sample_folder}/{os.path.splitext(os.path.basename(image))[0]}*ndvi_sample.h5")
            ndvi_sample_list = glob.glob(f"{sample_folder}/{os.path.splitext(os.path.basename(image))[0]}*ndvi_sample.h5")
            if len(ndvi_sample_list)>0:
                tmp_file_name = ndvi_sample_list[0]
            else:
                ndvi_sample_list = glob.glob(f"{sample_folder}/{os.path.splitext(os.path.basename(image))[0]}*ndvi_sample_cosi.h5")
                if len(ndvi_sample_list)>0:
                    tmp_file_name = ndvi_sample_list[0]


            if os.path.exists(tmp_file_name):
                sample_h5_list+=[tmp_file_name]

        sample_dict = load_ndvi_sample_h5(sample_h5_list)

        # get bin estimated by NDI or other variables
        sample_dict = estimate_bin_by_var(sample_dict, "ndi_samples", brdf_dict)
        
        export_flex_bin_json(sample_dict["brdf_dict"],config_dict['export'],os.path.basename(config_file).split(".json")[0])

    else:

        line_matrix_list = []
        solar_zn_type = brdf_dict['solar_zn_type']
        result_dict = {}
        print('solar_zn_type',solar_zn_type)

        for image in images:
            tmp_file_name = glob.glob(f"{sample_folder}/{os.path.splitext(os.path.basename(image))[0]}*matrix_coeffs*.json")[0]

            if os.path.exists(tmp_file_name):
                line_matrix_list+=[tmp_file_name]

        brdf_dict, matrix_coeff_list, band_list = load_matrix_json(line_matrix_list,load_band_mode)

        if isinstance(brdf_dict['solar_zn_type'],str):
            if brdf_dict['solar_zn_type'] == 'scene':
                #brdf_dict["solar_zn_norm_radians"]=float(sample_dict['mean_solar_zn'])
                print("Scene average solar zenith angle : %s degrees" % round(np.degrees(brdf_dict["solar_zn_norm_radians"]),3))
            elif isinstance(brdf_dict['solar_zn_type'],float):
                brdf_dict["solar_zn_norm_radians"]=solar_zn_type  #brdf_dict['solar_zn_type']
            else:
                print('Unrecognized solar zenith angle normalization')


        result_dict['brdf_dict'] = brdf_dict

        brdf_coeff_dict = calc_single_line_cov(matrix_coeff_list,brdf_dict['bins'], band_list) #,fit_type='ols'
        result_dict['brdf_dict']["coeffs"] = brdf_coeff_dict

        if config_dict['export']['coeffs'] and len(config_dict["corrections"]) > 0:
            print("Exporting correction coefficients.")
            export_coeffs_brdf(result_dict,config_dict['export'],images)

def load_ndvi_sample_h5(h5_file_list):
    solar_zn_list = []
    ndi_list = []

    for h5name in h5_file_list:
        h5_obj = h5py.File(h5name, "r")

        #set_solar_zn = h5_obj["location_samples"].attrs['set_solar_zn']
        sample_ndi = h5_obj["ndvi_samples"][()]

        h5_obj.close()


        ndi_list+=[sample_ndi]
        #solar_zn_list+=[set_solar_zn]

    return {
        #"kernels_samples":np.concatenate(combine_kernel,axis=0),
        #"reflectance_samples":np.concatenate(combine_refl,axis=0),
        "ndi_samples": np.concatenate(ndi_list),
        #"mean_solar_zn": np.array(solar_zn_list).mean(),
        #"bad_bands":bad_bands,
    }

def export_flex_bin_json(brdf_dict,export_dict,group_name):

    out_bin_dict = {
        "bin_type": brdf_dict["bin_type"],
        "num_bins": brdf_dict["num_bins"],
        "bins":     brdf_dict["bins"],
    }

    bin_file = f"{export_dict['output_dir']}/{group_name}_bin_setting.json"

    with open(bin_file, 'w') as outfile:
        json.dump(out_bin_dict,outfile)


def load_matrix_json(matrix_json_file_list,load_band_mode):
    print("start load_matrix_json", len(matrix_json_file_list))
    out_brdf_dict = {}
    line_solar_zn = []
    matrix_coeff_list = []
    for order, matrix_coeff_file in enumerate(matrix_json_file_list):
        with open(matrix_coeff_file, 'r') as infile:
            line_matrix_dict = json.load(infile)
            
            line_solar_zn += [line_matrix_dict["set_solar_zn"]]

            matrix_coeff_list += [line_matrix_dict["line_matrix"]]

            if order==0:
                out_brdf_dict = line_matrix_dict["brdf"]
                band_list = line_matrix_dict["used_band"] 

    avg_solor_zn = np.array(line_solar_zn).mean()
    out_brdf_dict["solar_zn_norm_radians"] = avg_solor_zn

    return out_brdf_dict, matrix_coeff_list, band_list

def load_sample_h5(h5_file_list,load_reflectance_mode):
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

        if i_order==0:
            bad_bands = h5_obj["bad_bands"][()]

        h5_obj.close()

        sample_nir=refl_samples[:,get_wave(850,wavelist)]
        sample_red=refl_samples[:,get_wave(660,wavelist)]
        sample_ndi = (sample_nir-sample_red)/(sample_nir+sample_red)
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
        "mean_solar_zn": np.array(solar_zn_list).mean(),
        "bad_bands":bad_bands,
    }

def calc_single_line_cov(matrix_dict_list,bin_dict, band_list):

    bin_based_cov_global = {}

    for bin_num in bin_dict:
        bin_based_cov_global[bin_num] = {'global_xtx':0,'global_xty':0}

    refl_nband = None
    sample_count=0
    for i_order, individual_matrix_dict in enumerate(matrix_dict_list):

        if i_order==0:
            band_nums = band_list # list(individual_matrix_dict.keys())
            refl_nband = len(band_nums) #refl_samples.shape[1]

        for bin_num in bin_dict:
            bin_based_cov_global[bin_num]['global_xtx']+=np.array(individual_matrix_dict[bin_num]['xtx_local'])
            bin_based_cov_global[bin_num]['global_xty']+=np.array(individual_matrix_dict[bin_num]['xty_local'])

    coeffs = np.zeros((len(list(bin_dict)), 3, refl_nband))

    for i, bin_num in enumerate(list(bin_dict)):
        coeffs[i] =  np.linalg.solve(bin_based_cov_global[bin_num]['global_xtx'], bin_based_cov_global[bin_num]['global_xty']) # vol ,geom, iso

    return {int(band_num): coeffs[:, :, j].tolist() for j, band_num in enumerate(band_nums)}



def export_coeffs_brdf(data_dict,export_dict,images):
    '''Export correction coefficients to file.
    '''

    for image in images:
        coeff_file = export_dict['output_dir']
        coeff_file += os.path.splitext(os.path.basename(image))[0]
        coeff_file += "_%s_coeffs_%s_chtc.json" % ("brdf",export_dict["suffix"])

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
