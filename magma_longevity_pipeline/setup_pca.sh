#!/bin/bash

if [ ! -f ~/EIG-6.1.4/src/convertf ]; then
    echo "Compiling EIGENSTRAT..."
    sudo apt install gfortran libgsl-dev libopenblas-dev liblapacke-dev
    cd ~
    wget https://storage.googleapis.com/broad-alkesgroup-public/EIGENSOFT/EIG-6.1.4.tar.gz
    tar -xzf EIG-6.1.4.tar.gz
    cd EIG-6.1.4/src
    sed -i 's|CFLAGS += -I../include|CFLAGS += -I../include -w -Wno-error -std=gnu89|' Makefile
    sed -i 's|LDLIBS += -lgfortran.*|LDLIBS += -no-pie -lgfortran -lrt -lgsl -llapacke -lopenblas -fopenmp -lm|' Makefile
    make
fi

PROJECT_DIR=$(pwd)

echo "Running convertf..."
~/EIG-6.1.4/src/convertf -p "$PROJECT_DIR/scripts/par.convertf.txt"

echo "Running smartpca..."
~/EIG-6.1.4/src/eigensrc/smartpca -p "$PROJECT_DIR/scripts/par.smartpca.txt"

echo "EIGENSTRAT PCA complete!"