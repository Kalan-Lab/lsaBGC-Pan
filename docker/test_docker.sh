#!/usr/bin/env bash

#############################################################################################################
##### This is same test set as for conda based installation but using the run_lsaBGC-Pan.sh wrapper instead.
#############################################################################################################

# RUN THIS IN THE SAME DIRECTORY AS THE run_lsaBGC-Pan.sh SCRIPT

# By default, the wrapper pulls raufs/lsabgc_pan:latest (linux/amd64) from Docker Hub. To instead test a locally built
# image without pulling, build it for linux/amd64 and set LSABGC_PAN_SKIP_PULL=1, e.g.:
#   docker build --platform linux/amd64 -t raufs/lsabgc_pan:latest .
#   LSABGC_PAN_SKIP_PULL=1 bash test_docker.sh
# A specific image/version can be tested by setting LSABGC_PAN_DOCKER_IMAGE (e.g. raufs/lsabgc_pan:1.2.0).

set -o errexit

# change permissions for run_lsaBGC-Pan.sh in this directory to allow execution.
chmod +x run_lsaBGC-Pan.sh

# Step 0: Download and uncompress test_case.tar.gz and cd into it.
rm -f test_case.tar.gz
wget https://github.com/Kalan-Lab/lsaBGC-Pan/raw/main/test_case.tar.gz
rm -rf test_case/
tar -zxvf test_case.tar.gz
cd test_case/

ln -sf ../run_lsaBGC-Pan.sh .

# run test
./run_lsaBGC-Pan.sh -g input_genomes/ -o lsabgc_pan_results/ -nb -c 4
