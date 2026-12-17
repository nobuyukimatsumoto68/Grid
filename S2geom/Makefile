# S2geom: standalone S^2 geometry + S^2 x R coupling generator (see README.md).
#
#   make                      build s2geom_gen and s2xr_gen
#   make test                 regression against tests/reference_h5 (needs h5diff)
#
# Override the paths on the command line or in the environment, e.g. on BU SCC:
#   make EIGEN_INC=/share/pkg.7/eigen/3.4.0/install/include/eigen3 HDF5_DIR=/share/pkg.8/hdf5/1.10.10/install
# or on macOS with Homebrew:
#   make EIGEN_INC=/opt/homebrew/include/eigen3 HDF5_DIR=/opt/homebrew

CXX ?= g++
CXXFLAGS ?= -O3 -std=c++17 -Wall -Wextra
EIGEN_INC ?= /usr/local/include/eigen3
HDF5_DIR ?= /usr/local

HEADERS = s2geom.h grid_ico.h s2xr_coeffs.h s2xr_h5.h

all: s2geom_gen s2xr_gen

s2geom_gen: s2geom_gen.cc s2geom.h
	$(CXX) $(CXXFLAGS) -I$(EIGEN_INC) -o $@ s2geom_gen.cc

s2xr_gen: s2xr_gen.cc $(HEADERS)
	$(CXX) $(CXXFLAGS) -I$(EIGEN_INC) -I$(HDF5_DIR)/include -o $@ s2xr_gen.cc -L$(HDF5_DIR)/lib -Wl,-rpath,$(HDF5_DIR)/lib -lhdf5

test: s2xr_gen
	H5DIFF=$(HDF5_DIR)/bin/h5diff bash tests/run_regression.sh

.PHONY: all test
