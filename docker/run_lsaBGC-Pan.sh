#!/bin/bash

# AUTHOR: Rauf Salamzade
# AFFILIATION: Kalan Lab, UW-Madison
# run_lsaBGC-Pan.sh

# function to determine absolute paths taken from peterh's respone on StackOverflow:
# https://stackoverflow.com/questions/3915040/how-to-obtain-the-absolute-path-of-a-file-via-shell-bash-zsh-sh
get_abs_filename() {
  # $1 : relative filename
  filename=$1
  parentdir=$(dirname "${filename}")

  if [ -d "${filename}" ]; then
      echo "$(cd "${filename}" && pwd)"
  elif [ -d "${parentdir}" ]; then
    echo "$(cd "${parentdir}" && pwd)/$(basename "${filename}")"
  fi
}

# The image is built for linux/amd64 (several bioconda dependencies, e.g. glmnet_py for pyseer and edlib, are not
# available for linux-aarch64). It is requested explicitly so it also runs (emulated) on arm64 hosts, such as Apple
# Silicon Macs.
readonly DOCKER_PLATFORM=linux/amd64

# The image to use can be changed by setting LSABGC_PAN_DOCKER_IMAGE (e.g. to a specific version such as
# raufs/lsabgc_pan:1.2.0 or to a locally built image). Set LSABGC_PAN_SKIP_PULL=1 to not pull the image from Docker Hub
# and only use the local copy.
readonly DOCKER_IMAGE=${LSABGC_PAN_DOCKER_IMAGE:-raufs/lsabgc_pan:latest}

# pull the image from Docker Hub - if pulling fails (e.g. no network access), fall back to a local copy if available.
pull_image() {
        if [[ "${LSABGC_PAN_SKIP_PULL:-0}" == "1" ]]; then
                return 0
        fi
        if ! docker pull --platform ${DOCKER_PLATFORM} ${DOCKER_IMAGE}; then
                if docker image inspect ${DOCKER_IMAGE} > /dev/null 2>&1; then
                        echo "Warning: unable to pull ${DOCKER_IMAGE} for ${DOCKER_PLATFORM}, trying the local copy instead." >&2
                else
                        echo "Error: unable to pull ${DOCKER_IMAGE} for ${DOCKER_PLATFORM} and no local copy exists." >&2
                        exit 1
                fi
        fi
}

# run the container, and if it fails to start because no linux/amd64 image is available, explain how to get one.
run_image() {
        local status=0
        docker run --platform ${DOCKER_PLATFORM} "$@" || status=$?
        if [[ ${status} -eq 125 ]]; then
                echo "Error: unable to start ${DOCKER_IMAGE} for ${DOCKER_PLATFORM}. If you built the image locally, make sure" >&2
                echo "it was built for ${DOCKER_PLATFORM}: docker build --platform ${DOCKER_PLATFORM} -t ${DOCKER_IMAGE} ." >&2
        fi
        return ${status}
}

## The following is also adapted from analogous file from BIG-SCAPE
if [[ $# -eq 0 || $1 == "-h" || $1 == "--help" || $1 == "-v" || $1 == "--version" ]]; then
        pull_image
        run_image \
        --detach=false \
        --rm \
        --user=$(id -u):$(id -g) \
        ${DOCKER_IMAGE} "$@"

else

        set -o errexit
        set -o nounset

        # Links within the container
        readonly CONTAINER_INPUT_DIR=/home/input
        readonly CONTAINER_OUTPUT_DIR=/home/output

        # variables for updating/input paths to account for Docker mounting

        DOCKER_VOLUME_ARGS=""
        EASY_ARGS=""
        OUTPUT_PARENT_DIR="NA"
        INPUT_MOUNT_COUNT=0

        # mount the parent directory of an input file/directory (read-only) at a dedicated location in the container
        # and print the corresponding path within the container. Each input gets its own mount point so that
        # multiple inputs (e.g. antiSMASH results together with precomputed GECCO results) do not collide.
        mount_input() {
                local abs_value
                abs_value=$(get_abs_filename "$1")
                if [[ -z "${abs_value}" || ! -e "${abs_value}" ]]; then
                        echo "Error: input path does not exist: $1" >&2
                        exit 1
                fi
                INPUT_MOUNT_COUNT=$((INPUT_MOUNT_COUNT + 1))
                local container_dir=${CONTAINER_INPUT_DIR}_${INPUT_MOUNT_COUNT}
                DOCKER_VOLUME_ARGS+="--volume $(dirname "${abs_value}"):${container_dir}:ro "
                if [[ -d "${abs_value}" ]]; then
                        MOUNTED_PATH="${container_dir}/$(basename "${abs_value}")/"
                else
                        MOUNTED_PATH="${container_dir}/$(basename "${abs_value}")"
                fi
        }

        while [[ ! $# -eq 0 ]]; do
                if [[ "$1" == '-g' || "$1" == '--genomes' ]]; then
                        # -g accepts one or more genome files/directories
                        shift
                        EASY_ARGS+="-g "
                        while [[ ! $# -eq 0 && "$1" != -* ]]; do
                                mount_input "$1"
                                EASY_ARGS+="${MOUNTED_PATH} "
                                shift
                        done
                elif [[ "$1" == '-a' || "$1" == '--antismash-results-directory' || \
                        "$1" == '-pg' || "$1" == '--precomputed-gecco-directory' || \
                        "$1" == '-mpf' || "$1" == '--manual-populations-file' ]]; then
                        FLAG=$1
                        shift
                        mount_input "$1"
                        EASY_ARGS+="${FLAG} ${MOUNTED_PATH} "
                        shift
                elif [[ "$1" == '-o' || "$1" == '--output-directory' ]]; then
                        shift
                        # create the parent of the output directory if needed, so its absolute path can be resolved
                        mkdir -p "$(dirname "$1")"
                        ABS_VALUE=$(get_abs_filename $1)
                        OUTPUT_DIR=$(basename $ABS_VALUE)
                        OUTPUT_PARENT_DIR=$(dirname $ABS_VALUE)
                        EASY_ARGS+="-o $CONTAINER_OUTPUT_DIR/$OUTPUT_DIR/ "
                        DOCKER_VOLUME_ARGS+="--volume $OUTPUT_PARENT_DIR:$CONTAINER_OUTPUT_DIR:rw "
                        shift
                else
                        EASY_ARGS+="$1 "
                        shift
                fi
            done

        if [[ ! -d ${OUTPUT_PARENT_DIR} && $OUTPUT_PARENT_DIR != "NA" ]]; then
                mkdir ${OUTPUT_PARENT_DIR}
        fi

        echo ${EASY_ARGS}
        # run workflow
        pull_image
        run_image ${DOCKER_VOLUME_ARGS} --detach=false --rm --user=$(id -u):$(id -g) ${DOCKER_IMAGE} ${EASY_ARGS}
fi
