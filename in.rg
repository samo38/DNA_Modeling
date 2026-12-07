# Run from the project root: ./lmp -in in.rg -var rg_target_nm 200
# Supply rg_target_nm on the command line. Other variables have defaults.
variable data index duplex.data
variable rg_k index 1.0
variable eq_steps index 10000
variable restrained_eq_steps index 100000
variable bias_steps index 10000000
variable sample_every index 1000
variable dump_every index 50000
variable temperature index 0.1
variable salt index 0.5
variable seed index 457145
variable output index rg

# Reduced oxDNA length unit = 0.8518 nm.
variable target_lj equal ${rg_target_nm}/0.8518
if "${target_lj} <= 0" then "print 'ERROR: rg_target_nm must be positive'" "quit 1"

units lj
boundary p p p
newton on
atom_style hybrid bond ellipsoid oxdna
atom_modify sort 0 1.0
read_data ${data}
set atom * mass 3.1575

neighbor 0.8 bin
# The data file places a single duplex in a large, mostly empty box.
neigh_modify every 1 delay 0 check yes binsize 12.0

# oxDNA2 bond interactions - FENE backbone
bond_style oxdna2/fene
bond_coeff * 2.0 0.25 0.7564
special_bonds lj 0 1 1

# oxDNA2 pair interactions
pair_style hybrid/overlay oxdna2/excv oxdna2/stk oxdna2/hbond oxdna2/xstk oxdna2/coaxstk oxdna2/dh
pair_coeff * * oxdna2/excv    2.0 0.7 0.675 2.0 0.515 0.5 2.0 0.33 0.32
pair_coeff * * oxdna2/stk     seqdep ${temperature} 1.3523 2.6717 6.0 0.4 0.9 0.32 0.75 1.3 0 0.8 0.9 0 0.95 0.9 0 0.95 2.0 0.65 2.0 0.65
pair_coeff * * oxdna2/hbond   seqdep 0.0 8.0 0.4 0.75 0.34 0.7 1.5 0 0.7 1.5 0 0.7 1.5 0 0.7 0.46 3.141592653589793 0.7 4.0 1.5707963267948966 0.45 4.0 1.5707963267948966 0.45
pair_coeff 1 4 oxdna2/hbond   seqdep 1.0678 8.0 0.4 0.75 0.34 0.7 1.5 0 0.7 1.5 0 0.7 1.5 0 0.7 0.46 3.141592653589793 0.7 4.0 1.5707963267948966 0.45 4.0 1.5707963267948966 0.45
pair_coeff 2 3 oxdna2/hbond   seqdep 1.0678 8.0 0.4 0.75 0.34 0.7 1.5 0 0.7 1.5 0 0.7 1.5 0 0.7 0.46 3.141592653589793 0.7 4.0 1.5707963267948966 0.45 4.0 1.5707963267948966 0.45
pair_coeff * * oxdna2/xstk    47.5 0.575 0.675 0.495 0.655 2.25 0.791592653589793 0.58 1.7 1.0 0.68 1.7 1.0 0.68 1.5 0 0.65 1.7 0.875 0.68 1.7 0.875 0.68
pair_coeff * * oxdna2/coaxstk 58.5 0.4 0.6 0.22 0.58 2.0 2.891592653589793 0.65 1.3 0 0.8 0.9 0 0.95 0.9 0 0.95 40.0 3.116592653589793
pair_coeff * * oxdna2/dh      ${temperature} ${salt} 0.815

# Initialize velocities and thermostat both translation and rotation.
velocity all create ${temperature} ${seed} mom yes
fix dynamics all nve/asphere
fix bath all langevin ${temperature} ${temperature} 2.5 $(v_seed+1:%.0f) angmom 10 zero yes
timestep 0.002

# Measure one mass-weighted Rg over both DNA strands.
compute rg all gyration
variable rg_nm equal 0.8518*c_rg
variable error_nm equal v_rg_nm-v_rg_target_nm
thermo ${sample_every}
thermo_style custom step temp pe ebond c_rg v_rg_nm
run ${eq_steps}

# E_bias = rg_k * (Rg - target_lj)^2 in reduced energy units.
fix restraint all spring/rg ${rg_k} ${target_lj}
thermo_style custom step temp pe ebond c_rg v_rg_nm v_error_nm
fix rg_log all ave/time ${sample_every} 1 ${sample_every} v_rg_nm v_error_nm file ${output}.dat &
    title1 "# Restrained duplex radius of gyration" title2 "# Step Rg_nm Rg_minus_target_nm"

# Let the duplex settle under the restraint before saving coordinates.
run ${restrained_eq_steps}

# Save only production frames, with a separate interval from the Rg log.
compute quat all property/atom quatw quati quatj quatk
dump trajectory all custom ${dump_every} ${output}.lammpstrj id mol type xu yu zu &
    c_quat[1] c_quat[2] c_quat[3] c_quat[4]
dump_modify trajectory sort id
run ${bias_steps}

write_data ${output}.final.data nocoeff
