#!/usr/bin/env bash
# Project 09 — installs the official LD score regression software (github.com/bulik/ldsc, Python 2.7) in an isolated micromamba
# environment inside WSL (~/ldsc_env). micromamba is the official static binary from micro.mamba.pm; packages come from conda-forge/bioconda.
set -e
cd ~
if [ ! -x ~/bin/micromamba ]; then
  mkdir -p ~/bin && curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj -C ~ bin/micromamba
fi
export MAMBA_ROOT_PREFIX=~/micromamba
~/bin/micromamba create -y -p ~/ldsc_env -c conda-forge -c bioconda python=2.7 "numpy<1.17" "scipy<1.3" "pandas<0.25" bitarray=0.8 nose pybedtools
[ -d ~/ldsc ] || git clone https://github.com/bulik/ldsc.git ~/ldsc
cd ~/ldsc && git log -1 --format="%H %cd" > ~/ldsc_version.txt
~/ldsc_env/bin/python ~/ldsc/ldsc.py -h | head -3
echo INSTALL_OK
