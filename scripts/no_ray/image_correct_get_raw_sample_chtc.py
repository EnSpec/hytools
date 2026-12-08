

import json
import os
import warnings
import sys
import numpy as np

import h5py

import hytools as ht
from hytools.io.envi import *
from hytools.topo import calc_topo_coeffs_single
from hytools.brdf import calc_brdf_coeffs_pre
from hytools.glint import set_glint_parameters
from hytools.masks import mask_create

warnings.filterwarnings("ignore")
np.seterr(divide='ignore', invalid='ignore')

def main():

    config_file = sys.argv[1]
    flightline_index = int(sys.argv[2])
    group_topo_bool = bool(int(sys.argv[3]))
    print("For Group Topo (no correction applied to samples)",group_topo_bool)

    with open(config_file, 'r') as outfile:
        config_dict = json.load(outfile)

    image = config_dict["input_files"][flightline_index]

    Ht_Obj = ht.HyTools()

    if config_dict['file_type'] == 'envi':
        anc_files = config_dict["anc_files"]
        Ht_Obj.read_file(image,config_dict['file_type'],anc_files[image])

    elif config_dict['file_type'] == 'neon':
        Ht_Obj.read_file(image,config_dict['file_type'],keep_open=True,chunk_cache_bytes=2**31)

    elif config_dict['file_type'] == 'ncav' or config_dict['file_type'] == 'emit':
        anc_files = config_dict["anc_files"]
        Ht_Obj.read_file(image,config_dict['file_type'],anc_files[image],keep_open=True,chunk_cache_bytes=2**31)

    Ht_Obj.create_bad_bands(config_dict['bad_bands'])

    non_water_count = np.count_nonzero(Ht_Obj.ndi()[Ht_Obj.mask['no_data']]>0.001)
    if non_water_count<50:
        print("Not enough ground pixels... exit")
        return

    for correction in config_dict["corrections"]:
        if correction =='topo':
            if group_topo_bool is False: # get single line topo coeffs 
                calc_topo_coeffs_single(Ht_Obj,config_dict['topo'])
        elif correction == 'brdf':
            brdf_dict = config_dict['brdf']
            if not "kernels_fit_type" in brdf_dict:
                brdf_dict["kernels_fit_type"]='ols'
            else:
                old_kernels_fit_type = config_dict['brdf']['kernels_fit_type']
                if config_dict['brdf']['kernels_fit_type']=='ols_gram':
                # In the raw pixel extraction phase of grouptopo correction, do not treat them "ols" and "ols_gram" differently
                    brdf_dict["kernels_fit_type"]='ols'
                    
            data_dict=calc_brdf_coeffs_pre(Ht_Obj,config_dict)
            print(f"{data_dict['kernel_samples'].shape[0]} pixels extracted.")
            export_h5(Ht_Obj,config_dict['export'],data_dict,group_topo_bool)

            if old_kernels_fit_type=="ols_gram":
                xtx, xty, feasible_sample_count = estimate_gram_cosine_i(data_dict,config_dict['topo'])  #data_dict["reflectance_samples"],data_dict["cos_i_samples"])
                data_dict["xtx_cosi"] = xtx
                data_dict["xty_cosi_refl"] = xty
                data_dict["feasible_sample_count"] = feasible_sample_count
                export_h5_small(Ht_Obj,config_dict['export'],data_dict,label='ndvi')


    if (config_dict['export']['coeffs'] and len(config_dict["corrections"]) > 0) and group_topo_bool is False:
        print("Exporting correction coefficients.")
        export_coeffs_topo(Ht_Obj,config_dict['export'])



def export_h5(hy_obj,export_dict,obj_dict,topo_bool):

    if topo_bool==False:
        out_filename = f"{export_dict['output_dir']}{os.path.splitext(os.path.basename(hy_obj.file_name))[0]}_prebrdf_sample.h5"
    else:
        out_filename = f"{export_dict['output_dir']}{os.path.splitext(os.path.basename(hy_obj.file_name))[0]}_pretopo_sample.h5"

    h5_obj = h5py.File(out_filename, "w")

    dset1 = h5_obj.create_dataset("kernels_samples", data=obj_dict["kernel_samples"]) #chunks=(50, 50), compression="gzip"
    dset2 = h5_obj.create_dataset("reflectance_samples", data=obj_dict["reflectance_samples"])
    dset3 = h5_obj.create_dataset("wavelengths", data=obj_dict["used_band"])
    dset1.attrs['set_solar_zn']=obj_dict['set_solar_zn']
    dset1.attrs['kernels_names']='["Volume","Geometry"]'
    dset1.attrs['Solar Zenith Unit']="Radians"

    dset4 = h5_obj.create_dataset("image_wavelengths", data=np.array(hy_obj.wavelengths))
    dset5 = h5_obj.create_dataset("bad_bands", data=np.array(hy_obj.bad_bands))

    dset6 = h5_obj.create_dataset("slope_samples", data=obj_dict["slope_samples"])
    dset6.attrs['Slope Unit']="Radians"
    dset7 = h5_obj.create_dataset("cosine_i_samples", data=obj_dict["cos_i_samples"])

    dset8 = h5_obj.create_dataset("ndvi_samples", data=obj_dict["ndvi_samples"])
    dset8.attrs['Description']="NDVI calculated by raw reflectances of 850nm and 660nm, and no correction is applied."

    dset9 = h5_obj.create_dataset("location_samples", data=obj_dict["location_samples"])

    h5_obj.close()
    print(f"{out_filename} saved.")

def export_h5_small(hy_obj,export_dict,obj_dict,label):

    out_filename = f"{export_dict['output_dir']}{os.path.splitext(os.path.basename(hy_obj.file_name))[0]}_{label}_sample_cosi.h5"

    h5_obj = h5py.File(out_filename, "w")

    dset1 = h5_obj.create_dataset("ndvi_samples", data=obj_dict["ndvi_samples"]) #compression="gzip"
    dset1.attrs['Description']="NDVI calculated by raw reflectances of 850nm and 660nm, and no correction is applied."
    dset2 = h5_obj.create_dataset("location_samples", data=obj_dict["location_samples"])
    dset3 = h5_obj.create_dataset("sensor_zenith_samples", data=obj_dict["sensor_zenith_samples"])
    dset4 = h5_obj.create_dataset("sensor_azimuth_samples", data=obj_dict["sensor_azimuth_samples"])
    dset3.attrs['Sensor Zenith Unit']="Radians"
    dset4.attrs['Sensor Azimuth Unit']="Radians"
    #dset2.attrs['set_solar_zn']=obj_dict['set_solar_zn']

    dset5 = h5_obj.create_dataset("xtx_cosi", data=obj_dict["xtx_cosi"])
    dset6 = h5_obj.create_dataset("xty_cosi_refl", data=obj_dict["xty_cosi_refl"])
    dset5.attrs["feasible_sample_count"] = obj_dict["feasible_sample_count"]
    dset6.attrs["feasible_sample_count"] = obj_dict["feasible_sample_count"]

    dset7 = h5_obj.create_dataset("used_band", data=obj_dict["used_band"])
    

    band_order_list = []
    for band_num,band in enumerate(hy_obj.bad_bands):
        if ~band:
            band_order_list+=[band_num]
    dset8 = h5_obj.create_dataset("band_order", data=band_order_list)

    h5_obj.close()
    print(f"{out_filename} saved.")

def export_coeffs_topo(hy_obj,export_dict):
    '''Export correction coefficients to file.
    '''
    for correction in hy_obj.corrections:
        if not correction == 'topo':
            continue

        coeff_file = export_dict['output_dir']
        coeff_file += os.path.splitext(os.path.basename(hy_obj.file_name))[0]
        coeff_file += "_%s_coeffs_%s_chtc.json" % (correction,export_dict["suffix"])

        with open(coeff_file, 'w') as outfile:
            if correction == 'topo':
                corr_dict = hy_obj.topo
            elif correction == 'glint':
                continue
            else:
                corr_dict = hy_obj.brdf
            json.dump(corr_dict,outfile)

def estimate_gram_cosine_i(data_dict, topo_dict):

    refl = data_dict["reflectance_samples"]
    cosine_i = data_dict["cos_i_samples"]
    ndi = data_dict["ndvi_samples"]
    slope = data_dict["slope_samples"]

    topo_calc_mask_keys = [ mk[0] for mk in topo_dict['calc_mask']]

    ndi_mask_order = topo_calc_mask_keys.index("ndi")
    anc_mask_order = [index for index, value in enumerate(topo_calc_mask_keys) if value == "ancillary"]

    anc_keys = [ topo_dict['calc_mask'][anc_i][1]["name"] for anc_i in anc_mask_order]
    anc_slope_order = anc_keys.index("slope")
    anc_cosinei_order = anc_keys.index("cosine_i")

    mask = np.ones(ndi.shape).astype(bool)

    mask &= (ndi >= float(topo_dict['calc_mask'][ndi_mask_order][1]['min'])) & (ndi <= float(topo_dict['calc_mask'][ndi_mask_order][1]['max']))
    mask &= (slope >= float(topo_dict['calc_mask'][anc_mask_order[anc_slope_order]][1]['min'])) & (slope <= float(topo_dict['calc_mask'][anc_mask_order[anc_slope_order]][1]['max']))
    mask &= (cosine_i >= float(topo_dict['calc_mask'][anc_mask_order[anc_cosinei_order]][1]['min'])) & (cosine_i <= float(topo_dict['calc_mask'][anc_mask_order[anc_cosinei_order]][1]['max']))

    feasible_sample_count=np.count_nonzero(mask)

    x = np.column_stack((cosine_i, np.ones(len(cosine_i))))[mask]
    y = refl[mask]
    
    xtx_local = x.T @ x
    xty_local = x.T @ y

    #coeffs = np.linalg.pinv(xtx_local)@xty_local

    return xtx_local, xty_local, feasible_sample_count

if __name__== "__main__":
    main()