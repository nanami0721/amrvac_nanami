FOBJECTS += mod_mhd_characteristic.t mod_mhd_phys.t mod_mhd_roe.t mod_mhd_hllc.t mod_mhd_eos.t mod_mhd.t mod_trac.t
mod_mhd_characteristic.o: mod_comm_lib.mod
mod_mhd.o: mod_mhd_characteristic.mod
FOBJECTS += mod_mhd_ct_radial_wall.t
mod_mhd_ct_radial_wall.o: mod_comm_lib.mod mod_eos.mod mod_functions_bfield.mod mod_global_parameters.mod
mod_mhd_ct_radial_wall.o: mod_mhd_characteristic.mod mod_mhd_phys.mod mod_usr_methods.mod mod_yinyang.mod
