#!/usr/bin/env bash
# Pull the pipeline's container images into the Nextflow Apptainer cache before a run.
#
# Without this, the Nextflow head job runs `apptainer pull` itself the first time it meets an
# image, and the squashfs build of that pull (mksquashfs, all cores, a cache sized from the node's
# physical memory) is charged to the head job: it then needs ~16 GB instead of a few. Run this
# once per new image (or image tag) as its own job with enough memory; Nextflow finds the images
# in the cache under the same file names and skips the pull.
#
#   sbatch --mem=32G --cpus-per-task=4 --time=2:00:00 --wrap \
#       "nextflow/scripts/pull_apptainer_images.sh -p cbe"
#
# Images and cache dir come from `nextflow config -flat` of this repo (with -p <profile>, the
# profile's apptainer.cacheDir); give images as arguments and the cache dir with -d instead to
# skip that, e.g. for a --cellranger_container or --pipseq_container of your own.

set -euo pipefail

usage() {
    cat <<EOF
Usage: $(basename "$0") [-p profile] [-d cache_dir] [-n nextflow] [-l] [image ...]
  -p profile    Nextflow profile whose apptainer.cacheDir is used (e.g. cbe)
  -d cache_dir  Apptainer cache dir (default: apptainer.cacheDir of the config, else
                \$NXF_APPTAINER_CACHEDIR)
  -n nextflow   Nextflow executable to read the config with (default: nextflow)
  -l            Only list the images, whether they are cached and their cache files
  image ...     Images to pull (default: every literal container image of the config, plus the
                *Container params, e.g. the Cell Ranger and PIPseq images)
EOF
}

profile=""
cache_dir=""
nextflow_bin="nextflow"
list_only=0
while getopts "p:d:n:lh" opt; do
    case "$opt" in
        p) profile="$OPTARG" ;;
        d) cache_dir="$OPTARG" ;;
        n) nextflow_bin="$OPTARG" ;;
        l) list_only=1 ;;
        h) usage; exit 0 ;;
        *) usage >&2; exit 2 ;;
    esac
done
shift $((OPTIND - 1))

repo_nf="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
images=("$@")

if [[ ${#images[@]} -eq 0 || -z "$cache_dir" ]]; then
    config_args=(config -flat)
    [[ -n "$profile" ]] && config_args+=(-profile "$profile")
    flat="$("$nextflow_bin" "${config_args[@]}" "$repo_nf")"
    if [[ ${#images[@]} -eq 0 ]]; then
        # literal `container = 'image'` settings and `params.<x>Container = 'image'` defaults;
        # closures are skipped, their images are the *Container params
        mapfile -t images < <(
            printf '%s\n' "$flat" |
                sed -nE "s/^process\..*\.container = '([^']+)'$/\1/p; s/^params\.[A-Za-z0-9_]*Container = '([^']+)'$/\1/p" |
                sort -u
        )
    fi
    if [[ -z "$cache_dir" ]]; then
        cache_dir="$(printf '%s\n' "$flat" | sed -nE "s/^apptainer\.cacheDir = '([^']+)'$/\1/p")"
    fi
fi
cache_dir="${cache_dir:-${NXF_APPTAINER_CACHEDIR:-}}"
if [[ -z "$cache_dir" ]]; then
    echo "No cache dir: give -d, -p with a profile that sets apptainer.cacheDir, or set NXF_APPTAINER_CACHEDIR" >&2
    exit 2
fi
if [[ ${#images[@]} -eq 0 ]]; then
    echo "No container images found in the config of $repo_nf" >&2
    exit 2
fi

# the file name Nextflow looks for (nextflow.container.SingularityCache.simpleName)
cache_name() {
    local name="${1#*://}" ext=".img"
    if [[ "$name" == *.sif:* ]]; then
        ext=".sif"
        name="${name/.sif:/-}"
    elif [[ "$name" == *.sif ]]; then
        ext=".sif"
        name="${name%.sif}"
    fi
    name="${name//:/-}"
    printf '%s%s' "${name//\//-}" "$ext"
}

mkdir -p "$cache_dir"
status=0
for image in "${images[@]}"; do
    # a local image file is used as it is by Nextflow, nothing to pull
    if [[ "$image" == /* || -f "$image" ]]; then
        if [[ $list_only -eq 1 ]]; then
            state="missing"
            [[ -e "$image" ]] && state="local"
            printf '%s\t%s\t%s\n' "$state" "$image" "$image"
        else
            echo "local image file, not pulled: $image"
        fi
        continue
    fi
    target="$cache_dir/$(cache_name "$image")"
    if [[ $list_only -eq 1 ]]; then
        state="missing"
        [[ -e "$target" ]] && state="present"
        printf '%s\t%s\t%s\n' "$state" "$image" "$target"
        continue
    fi
    if [[ -e "$target" ]]; then
        echo "present: $image ($target)"
        continue
    fi
    url="$image"
    [[ "$url" == *://* ]] || url="docker://$url"
    echo "pulling: $url -> $target"
    tmp="$(mktemp "$target.XXXXXX.pulling")"
    rm -f "$tmp"
    if apptainer pull --name "$tmp" "$url"; then
        mv -f "$tmp" "$target"
    else
        rm -f "$tmp"
        echo "FAILED: $image" >&2
        status=1
    fi
done
exit $status
