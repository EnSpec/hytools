

import json
import os
import warnings
import sys
import numpy as np

import h5py

import hytools as ht
from hytools.io.envi import *
from hytools.topo import calc_topo_coeffs_single
from hytools.brdf import calc_brdf_coeffs_pre, ndvi_stratify_samples, samples_after_binning

warnings.filterwarnings("ignore")
np.seterr(divide='ignore', invalid='ignore')

def main():

    config_file = sys.argv[1]
    flightline_index = int(sys.argv[2])

    bin_setting = sys.argv[3]
    refl_ndvi_location_h5 = sys.argv[4]

    topo_precomputed = False
    if len(sys.argv)>5:
        topo_precomputed = True
        topo_coeff = sys.argv[5]

    with open(config_file, 'r') as outfile:
        config_dict = json.load(outfile)

    with open(bin_setting, 'r') as binfile:
        bin_dict = json.load(binfile)

    with open(topo_coeff, 'r') as topo_file:
        topo_dict = json.load(topo_file)

    bool_recalculate_ndi = False  
    sample_dict = load_sample_h5([refl_ndvi_location_h5],bool_recalculate_ndi)
    image = config_dict["input_files"][flightline_index]

    for correction in config_dict["corrections"]:
        if correction =='topo':
            if topo_precomputed:
                apply_topo_scsc(sample_dict, topo_dict)
            #else:
            #    calc_topo_coeffs_single(Ht_Obj,config_dict['topo'])

        elif correction == 'brdf':
            for h5name in sample_dict:
                print("update_brdf_dict")
                sample_ndi = sample_dict[h5name]["ndi_samples"]  #Ht_Obj.ndi()[locations[:,0],locations[:,1]]

                update_brdf_dict(config_dict,bin_dict)

                refl_samples = sample_dict[h5name]["reflectance_samples"] #data_dict["reflectance_samples"]
                kernel_samples = sample_dict[h5name]["kernel_samples"] #data_dict["kernel_samples"]
                line_bin = line_bin_cov(refl_samples,kernel_samples,sample_ndi,bin_dict['bins'])

                band_order_list = []
                for band_num,band in enumerate(sample_dict[h5name]["bad_bands"]):
                    if ~band:
                        band_order_list+=[band_num]


                if config_dict["brdf"]["kernels_fit_type"] in ['ols_gram']:
                    export_h5_matrix(config_dict["brdf"],config_dict['export'],sample_dict[h5name]["set_solar_zn"],line_bin,image,band_order_list,ext='ndvi')

def update_brdf_dict(config_dict,bin_dict):
    for key in bin_dict:
        config_dict["brdf"][key] = bin_dict[key]


def line_bin_cov(refl_samples,kernel_samples,sample_ndi,bin_dict):

    ndi_mask_dict = {"ndi_samples":sample_ndi,
                     "brdf_dict":{'bins':bin_dict},
                    }
    ndvi_stratify_samples(ndi_mask_dict) # a new tag 'ndvi_classes' is inserted inside the dict
    classes = ndi_mask_dict["ndvi_classes"] # mask and bins classes

    out_bin_based_cov = { }

    print("kernel_samples.shape:",kernel_samples.shape)

    for i, bin_num in enumerate(list(bin_dict)):
        bin_mask = (classes == int(bin_num))
        x_subset = kernel_samples[bin_mask]
        x_subset = np.column_stack((x_subset, np.ones(len(x_subset))))
        y_subset = refl_samples[bin_mask]

        xtx_local = x_subset.T @ x_subset
        xty_local = x_subset.T @ y_subset

        out_bin_based_cov[bin_num] = {'xtx_local':xtx_local,
                               'xty_local':xty_local,
                               }

        #xty_local = np.einsum('ij,ik->', x_subset,y_subset, optimize='optimal')

    return out_bin_based_cov




def ndvi_stratify_location(ndvi,brdf_dict):
    class_mask = np.zeros(ndvi.shape)

    for bin_num in brdf_dict['bins']:
        start,end =  brdf_dict['bins'][bin_num]
        bin_mask = (ndvi > start) & (ndvi <= end)
        class_mask[bin_mask] = class_mask[bin_mask] * int(bin_num)

    class_mask = class_mask.astype(np.int8)
    return class_mask


def export_h5_matrix(brdf_dict,export_dict,set_solar_zn_0,line_bin_dict,image,band_list,ext='ndvi'):

    if ext is None:
        coeff_file = os.path.join(export_dict['output_dir'], f'{os.path.splitext(os.path.basename(image))[0]}_matrix_coeffs_chtc.json')
    else:
        coeff_file = os.path.join(export_dict['output_dir'], f'{os.path.splitext(os.path.basename(image))[0]}_matrix_coeffs_chtc_{ext}.json')
    print(coeff_file)

    out_dict = {}
    out_dict["brdf"] = brdf_dict #hy_obj.brdf #["brdf"]
    out_dict["set_solar_zn"] = float(set_solar_zn_0)
    out_dict["used_band"] = band_list
    out_dict["line_matrix"] = {int(bin_num): {"xtx_local":line_bin_dict[bin_num]["xtx_local"].tolist(), "xty_local":line_bin_dict[bin_num]["xty_local"].tolist()} for bin_num in line_bin_dict}
    with open(coeff_file, 'w') as outfile:
        json.dump(out_dict,outfile) 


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


def load_sample_h5(h5_file_list,bool_recalculate_ndi):

    h5_all_dict = {}

    bad_bands=None #get from the 1st image

    for i_order, h5name in enumerate(h5_file_list):
        h5_obj = h5py.File(h5name, "r")
        wavelist = h5_obj["wavelengths"][()]
        full_image_wavelist = h5_obj["image_wavelengths"][()]
        set_solar_zn = h5_obj["kernels_samples"].attrs['set_solar_zn']
        refl_samples = h5_obj["reflectance_samples"][()]
        kernel_samples = h5_obj["kernels_samples"][()]
        slope_samples = h5_obj["slope_samples"][()]
        cosine_i_samples = h5_obj["cosine_i_samples"][()]
        bad_bands = h5_obj["bad_bands"][()]



        if bool_recalculate_ndi:
            sample_nir=refl_samples[:,get_wave(850,wavelist)]
            sample_red=refl_samples[:,get_wave(660,wavelist)]
            sample_ndi = (sample_nir-sample_red)/(sample_nir+sample_red)
        else:
            sample_ndi = h5_obj["ndvi_samples"][()]

        h5_obj.close()

        h5_all_dict[h5name] =  {
          "kernel_samples":kernel_samples,
          "reflectance_samples":refl_samples,
          "ndi_samples":sample_ndi,
          "bad_bands":bad_bands,
          "full_image_wavelist":full_image_wavelist,
          "set_solar_zn":set_solar_zn,
          "wavelist":wavelist,
          "slope_samples":slope_samples,
          "cosine_i_samples":cosine_i_samples,
          "topo_dict":None,
        }

    return h5_all_dict


def apply_topo_scsc(sample_dict,topo_dict):
    for h5_name in sample_dict.keys():        
        data_dict = sample_dict[h5_name]
        slope = data_dict['slope_samples']
        c1 = np.cos(slope) * np.cos(data_dict['set_solar_zn'])
        cosine_i = data_dict['cosine_i_samples']
        ndi = data_dict['ndi_samples']
        refl_samples = data_dict['reflectance_samples']

        C_arr = np.array(list(topo_dict['coeffs'].values()))

        topo_calc_mask_keys = [ mk[0] for mk in topo_dict['apply_mask']]

        ndi_mask_order = topo_calc_mask_keys.index("ndi")
        anc_mask_order = [index for index, value in enumerate(topo_calc_mask_keys) if value == "ancillary"]

        anc_keys = [ topo_dict['apply_mask'][anc_i][1]["name"] for anc_i in anc_mask_order]
        anc_slope_order = anc_keys.index("slope")
        anc_cosinei_order = anc_keys.index("cosine_i")

        mask = np.ones(ndi.shape).astype(bool)

        mask &= (ndi >= float(topo_dict['apply_mask'][ndi_mask_order][1]['min'])) & (ndi <= float(topo_dict['apply_mask'][ndi_mask_order][1]['max']))
        mask &= (slope >= float(topo_dict['apply_mask'][anc_mask_order[anc_slope_order]][1]['min'])) & (slope <= float(topo_dict['apply_mask'][anc_mask_order[anc_slope_order]][1]['max']))
        mask &= (cosine_i >= float(topo_dict['apply_mask'][anc_mask_order[anc_cosinei_order]][1]['min'])) & (cosine_i <= float(topo_dict['apply_mask'][anc_mask_order[anc_cosinei_order]][1]['max']))


        for band_order in range(refl_samples.shape[1]):
            band = np.copy(refl_samples[:,band_order])
            correction_factor = (c1 + C_arr[band_order])/(cosine_i + C_arr[band_order])
            band[mask] = band[mask]*correction_factor[mask]
            refl_samples[:,band_order]=band

if __name__== "__main__":
    main()