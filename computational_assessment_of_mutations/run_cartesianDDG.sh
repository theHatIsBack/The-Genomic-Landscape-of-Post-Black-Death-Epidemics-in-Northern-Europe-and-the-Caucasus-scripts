#!/bin/bash
DDG=$ROSETTABIN/cartesian_ddg.static.macosclangrelease
pdb="fold_paba_mut_model_0_0001.pdb"
mut_file="mut.txt"

$DDG\
    -database $ROSETTA_DB\
    -s $pdb\
    -ddg::iterations 5\
    -ddg::score_cutoff 1.0\
    -ddg::dump_pdbs false\
    -ddg::bbnbrs 1\
    -score:weights ref2015_cart\
    -ddg::mut_file $mut_file\
    -ddg:frag_nbrs 2\
    -ignore_zero_occupancy false\
    -missing_density_to_jump \
    -ddg:flex_bb false\
    -ddg::force_iterations false\
    -fa_max_dis 9.0\
    -ddg::json true\
    -ddg:legacy false
