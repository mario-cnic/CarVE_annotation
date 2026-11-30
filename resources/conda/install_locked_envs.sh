#!/usr/bin/env bash
# Build the RP-01 environments at stable, content-addressed paths.
set -euo pipefail
umask 022

if [[ $# -gt 1 || $(uname -s) != Linux || $(uname -m) != x86_64 ]]; then
    echo "Usage on Linux x86_64: bash $0 [environment-root]" >&2
    exit 2
fi

lock_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)
env_root=${1:-/data_lab_PGP/resources/annotation/conda_envs}
if [[ "$env_root" == /data_lab_PGP || "$env_root" == /data_lab_PGP/* ]] && ! mountpoint -q /data_lab_PGP; then
    echo "Canonical /data_lab_PGP mount is unavailable" >&2
    exit 1
fi
mamba_bin=${MAMBA_EXE:-mamba}
command -v "$mamba_bin" >/dev/null || { echo "Set MAMBA_EXE to mamba or add it to PATH" >&2; exit 2; }

mkdir -p -- "$env_root"
env_root=$(cd "$env_root" && pwd -P)
cache=$(mktemp -d /tmp/annotation-env-cache.XXXXXXXX)
build_dir=''
published=''
relative_prefix=''
cleanup() {
    # A signal can arrive after publication but before the temporary path is cleared.
    if [[ -n "$build_dir" ]] && [[ ! -L "$published" || $(readlink -- "$published") != "$relative_prefix" ]]; then
        rm -rf -- "$build_dir"
    fi
    rm -rf -- "$cache"
}
trap cleanup EXIT

for name in genomics spliceai_env pangolin_env; do
    stem="$lock_dir/$name.linux-64"
    locks=("$stem.conda.lock")
    if [[ "$name" != genomics ]]; then
        locks+=("$stem.pip.lock")
    fi
    checksum=$(cat -- "${locks[@]}" | sha256sum)
    digest=${checksum%% *}
    parent="$env_root/$name"
    published="$parent/$digest"

    if [[ -e "$published" || -L "$published" ]]; then
        if [[ -f "$published/annotation-env-lock.sha256" && $(< "$published/annotation-env-lock.sha256") == "$digest" ]]; then
            printf 'Ready: %s\n' "$published"
            continue
        fi
        echo "Existing path does not contain the expected lock marker: $published" >&2
        exit 1
    fi

    # Conda embeds the install prefix in files. Keep it in place, then publish the symlink atomically.
    mkdir -p -- "$parent/.builds"
    build_dir=$(mktemp -d "$parent/.builds/$digest.XXXXXXXX")
    prefix="$build_dir/env"
    relative_prefix=".builds/$(basename "$build_dir")/env"
    "$mamba_bin" create --yes --no-rc --no-env --always-copy --root-prefix "$cache" \
        --prefix "$prefix" --file "${locks[0]}"
    if [[ ${#locks[@]} -eq 2 ]]; then
        "$prefix/bin/python" -I -m pip --isolated --disable-pip-version-check install \
            --no-cache-dir --no-index --no-deps --require-hashes --requirement "${locks[1]}"
    fi
    printf '%s\n' "$digest" > "$prefix/annotation-env-lock.sha256"
    chmod a+rx -- "$build_dir"
    if ln -sT -- "$relative_prefix" "$published"; then
        build_dir=''
    elif [[ -f "$published/annotation-env-lock.sha256" && $(< "$published/annotation-env-lock.sha256") == "$digest" ]]; then
        rm -rf -- "$build_dir"
        build_dir=''
    else
        exit 1
    fi
    printf 'Ready: %s\n' "$published"
done
