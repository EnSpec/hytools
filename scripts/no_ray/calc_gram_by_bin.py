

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
#from hytools.glint import set_glint_parameters
#from hytools.masks import mask_create

warnings.filterwarnings("ignore")
np.seterr(divide='ignore', invalid='ignore')

def main():

    config_file = sys.argv[1]
    flightline_index = int(sys.argv[2])

    bin_setting = sys.argv[3]
    ndvi_location_h5 = sys.argv[4]

    topo_precomputed = False
    if len(sys.argv)>5:
        topo_precomputed = True
        topo_coeff = sys.argv[5]

    with open(config_file, 'r') as outfile:
        config_dict = json.load(outfile)

    with open(bin_setting, 'r') as binfile:
        bin_dict = json.load(binfile)

    with h5py.File(ndvi_location_h5, "r") as h5_obj:
        sample_ndi = h5_obj["ndvi_samples"][()]
        locations = h5_obj["location_samples"][()]
        previou_sensor_za = h5_obj["sensor_zenith_samples"][()]
        h5_obj.close()

    print("sample_ndi[range]:",sample_ndi.min(),sample_ndi.max())
    print("previou_sensor_za[range]:",previou_sensor_za.min(),previou_sensor_za.max())

    image = config_dict["input_files"][flightline_index]

    Ht_Obj = ht.HyTools()

    if config_dict['file_type'] == 'envi':
        anc_files = config_dict["anc_files"]
        Ht_Obj.read_file(image,config_dict['file_type'],anc_files[image])

    elif config_dict['file_type'] == 'neon':
        Ht_Obj.read_file(image,config_dict['file_type'])

    Ht_Obj.create_bad_bands(config_dict['bad_bands'])

    for correction in config_dict["corrections"]:
        if correction =='topo':
            if topo_precomputed:
                calc_topo_coeffs_single(Ht_Obj,{"type":"precomputed", "coeff_files":{image:topo_coeff}})
            else:
                calc_topo_coeffs_single(Ht_Obj,config_dict['topo'])

        elif correction == 'brdf':
            print("update_brdf_dict")
            tmp_ndi = Ht_Obj.ndi()[locations[:,0],locations[:,1]]
            print("tmp_ndi[range]:",tmp_ndi.min(),tmp_ndi.max())
            update_brdf_dict(config_dict,bin_dict)
            ndvi_stratify_location(Ht_Obj,locations,bin_dict) # set location as mask
            data_dict=calc_brdf_coeffs_pre(Ht_Obj,config_dict)

            print(f"{data_dict['kernel_samples'].shape[0]} pixels extracted.")

            print("sensor_zenith_samples [range]:",data_dict['sensor_zenith_samples'].min(),data_dict['sensor_zenith_samples'].max())
            print("ndvi_samples [range]:",sample_ndi.min(),sample_ndi.max())

            refl_samples = data_dict["reflectance_samples"]
            kernel_samples = data_dict["kernel_samples"]
            line_bin = line_bin_cov(refl_samples,kernel_samples,sample_ndi,bin_dict['bins'])

            band_order_list = []
            for band_num,band in enumerate(Ht_Obj.bad_bands):
                if ~band:
                    band_order_list+=[band_num]


            if config_dict["brdf"]["kernels_fit_type"] in ['ols_gram']:
                export_h5_matrix(Ht_Obj,config_dict['export'],data_dict["set_solar_zn"],line_bin,image,band_order_list,ext='ndvi')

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




def ndvi_stratify_location(hy_obj,locations,brdf_dict):
    class_mask = np.zeros((hy_obj.lines, hy_obj.columns))
    class_mask[locations[:,0],locations[:,1]] = 1

    ndvi = hy_obj.ndi()

    for bin_num in brdf_dict['bins']:
        start,end =  brdf_dict['bins'][bin_num]

        bin_mask = (ndvi > start) & (ndvi <= end)
        class_mask[bin_mask] = class_mask[bin_mask] * int(bin_num)

    class_mask = class_mask.astype(np.int8)
    hy_obj.ancillary['ndvi_classes'] = class_mask


def export_h5_matrix(hy_obj,export_dict,set_solar_zn_0,line_bin_dict,image,band_list,ext='ndvi'):

    if ext is None:
        coeff_file = os.path.join(export_dict['output_dir'], f'{os.path.splitext(os.path.basename(image))[0]}_matrix_coeffs_chtc.json')
    else:
        coeff_file = os.path.join(export_dict['output_dir'], f'{os.path.splitext(os.path.basename(image))[0]}_matrix_coeffs_chtc_{ext}.json')
    print(coeff_file)

    out_dict = {}
    out_dict["brdf"] = hy_obj.brdf #["brdf"]
    out_dict["set_solar_zn"] = float(set_solar_zn_0)
    out_dict["used_band"] = band_list
    out_dict["line_matrix"] = {int(bin_num): {"xtx_local":line_bin_dict[bin_num]["xtx_local"].tolist(), "xty_local":line_bin_dict[bin_num]["xty_local"].tolist()} for bin_num in line_bin_dict}

    with open(coeff_file, 'w') as outfile:
        json.dump(out_dict,outfile) 



if __name__== "__main__":
    main()