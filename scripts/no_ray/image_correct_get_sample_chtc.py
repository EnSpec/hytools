

import json
import os
import warnings
import sys
import numpy as np

import h5py

sys.path.append("/home/ye6/hys_test/gdrive_test/temp/git_wd/hytools_test/hytools/src")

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

    with open(config_file, 'r') as outfile:
        config_dict = json.load(outfile)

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
            calc_topo_coeffs_single(Ht_Obj,config_dict['topo'])

        elif correction == 'brdf':

            if "kernels_fit_type" not in config_dict["brdf"]:
                config_dict["brdf"]["kernels_fit_type"] = "ols"
            else:
                if config_dict["brdf"]["kernels_fit_type"] not in ['ols','ols_gram']:
                    config_dict["brdf"]["kernels_fit_type"] = "ols"

            if config_dict["brdf"]["kernels_fit_type"] in ['ols']:  #,'lasso','ridge'
                data_dict=calc_brdf_coeffs_pre(Ht_Obj,config_dict)
                print(f"{data_dict['kernel_samples'].shape[0]} pixels extracted.")
                export_h5(Ht_Obj,config_dict['export'],data_dict)
            elif config_dict["brdf"]["kernels_fit_type"] in ['ols_gram']:
                data_dict=calc_brdf_coeffs_pre(Ht_Obj,config_dict,small=True)
                print(f"{data_dict['ndvi_samples'].shape[0]} pixels extracted.")
                export_h5_small(Ht_Obj,config_dict['export'],data_dict,label='ndvi')

    if config_dict['export']['coeffs'] and len(config_dict["corrections"]) > 0:
        print("Exporting correction coefficients.")
        c_fit_type=config_dict['topo']['c_fit_type']
        export_coeffs_topo(Ht_Obj,config_dict['export'],c_fit_type)


def export_h5(hy_obj,export_dict,obj_dict):

    out_filename = f"{export_dict['output_dir']}{os.path.splitext(os.path.basename(hy_obj.file_name))[0]}_prebrdf_sample.h5"

    h5_obj = h5py.File(out_filename, "w")

    dset1 = h5_obj.create_dataset("kernels_samples", data=obj_dict["kernel_samples"]) #compression="gzip"
    dset2 = h5_obj.create_dataset("reflectance_samples", data=obj_dict["reflectance_samples"])
    dset3 = h5_obj.create_dataset("wavelengths", data=obj_dict["used_band"])
    dset1.attrs['set_solar_zn']=obj_dict['set_solar_zn']
    dset1.attrs['Solar Zenith Unit']="Radians"
    dset1.attrs['kernels_names']='["Volume","Geometry"]'

    dset4 = h5_obj.create_dataset("image_wavelengths", data=np.array(hy_obj.wavelengths))
    dset5 = h5_obj.create_dataset("bad_bands", data=np.array(hy_obj.bad_bands))

    ndi_samples = obj_dict["ndvi_samples"]
    if isinstance(ndi_samples, np.ndarray):
        if ndi_samples.size > 0:
            dset6 = h5_obj.create_dataset("ndvi_samples", data=ndi_samples)
            dset6.attrs['Description']="NDVI calculated by raw reflectances of 850nm and 660nm, and no correction is applied."

    h5_obj.close()
    print(f"{out_filename} saved.")

def export_h5_small(hy_obj,export_dict,obj_dict,label):

    out_filename = f"{export_dict['output_dir']}{os.path.splitext(os.path.basename(hy_obj.file_name))[0]}_{label}_sample.h5"

    h5_obj = h5py.File(out_filename, "w")

    dset1 = h5_obj.create_dataset("ndvi_samples", data=obj_dict["ndvi_samples"]) #compression="gzip"
    dset1.attrs['Description']="NDVI calculated by raw reflectances of 850nm and 660nm, and no correction is applied."
    dset2 = h5_obj.create_dataset("location_samples", data=obj_dict["location_samples"])
    dset3 = h5_obj.create_dataset("sensor_zenith_samples", data=obj_dict["sensor_zenith_samples"])
    dset4 = h5_obj.create_dataset("sensor_azimuth_samples", data=obj_dict["sensor_azimuth_samples"])
    dset3.attrs['Sensor Zenith Unit']="Radians"
    dset4.attrs['Sensor Azimuth Unit']="Radians"

    h5_obj.close()
    print(f"{out_filename} saved.")

def export_coeffs_topo(hy_obj,export_dict,c_fit_type):
    '''Export correction coefficients to file.
    '''
    for correction in hy_obj.corrections:
        if not (correction == 'topo'):
            continue

        coeff_file = export_dict['output_dir']
        coeff_file += os.path.splitext(os.path.basename(hy_obj.file_name))[0]
        coeff_file += "_%s_coeffs_%s_chtc_%s.json" % (correction,export_dict["suffix"],c_fit_type)

        with open(coeff_file, 'w') as outfile:
            if correction == 'topo':
                corr_dict = hy_obj.topo
            elif correction == 'glint':
                continue
            else:
                corr_dict = hy_obj.brdf
            json.dump(corr_dict,outfile)

if __name__== "__main__":
    main()
