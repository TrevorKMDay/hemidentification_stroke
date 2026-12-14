#!/bin/bash

home=/Users/tkmd/MyDrive/Projects/hemisphere_fingerprinting_stroke/code

input_all=group-all_parc-brainnetome_normed.pickle
# fp_man=~/MyDrive/Projects/apply_hemiconnectome/bin/fingerprinting_manager.py

hi_ver=0.6.1-cols

mkdir -p results/null/

# Predict hemi from HC data ====================================================

outcome="hemi"

echo "${outcome}"
oname="input-hc_outcome-hemi_nulldist.csv"

docker run --rm \
    -v ${home}/input:/input/        \
    -v ${home}/results/null:/results \
    hemidentification:${hi_ver}     \
        --file_conflict compare     \
        -k PatientStatus HC         \
           status train_and_test -- \
        null                        \
            -n 10000  -y            \
            /input/${input_all}     \
            /results/${oname}       \
            ${outcome}

# Predict all outcomes from everyone ===========================================

# Both predict hemi alone (1 LD); or
# Class: HC LH/RH + LHS RH (2 LDs)
for outcome in PatientStatus hemi class ; do

    # This is the self-to-self classification

    echo "${outcome}"
    oname="input-all_outcome-${outcome}_nulldist.csv"

    docker run --rm \
        -v ${home}/input:/input/        \
        -v ${home}/results/null:/results \
        hemidentification:${hi_ver}     \
            --file_conflict compare     \
            -k status train_and_test -- \
            null                        \
                -n 10000  -y            \
                /input/${input_all}     \
                /results/${oname}       \
                ${outcome}

done