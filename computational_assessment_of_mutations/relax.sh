pdb="fold_paba_mut_model_0.pdb"
$ROSETTABIN/rosetta_scripts.static.macosclangrelease \
    -database $ROSETTA_DB \
    -s $pdb \
    -parser:protocol relax.xml \
    -default_max_cycles 200 \
    -missing_density_to_jump \
    -ignore_zero_occupancy false \
    -fa_max_dis 9
