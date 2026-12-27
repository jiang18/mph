
# -----------------------------------------------------------------
#   Makefile for MPH 
#   
#   Supported platforms: Linux
# ---------------------------------------------------------------------

EFILE = mph

# Intel oneAPI DPC++/C++ Compiler
CXX = icpx

# Compiler flags
CXXFLAGS = -Wall -O3 -qmkl -qopenmp -std=c++11 -static 
# Includes
# Change the EIGEN path before compiling.
INCLUDES = -I/home/jjiang26/software/eigen-3.4.0

SRC_DIR := ./src
SRCS := $(wildcard $(SRC_DIR)/*.cpp)
HDRS := $(wildcard $(SRC_DIR)/*.h)

# pgenlib from PLINK 2.0 (https://github.com/chrchang/plink-ng) for reading BED/PGEN files
PGEN_SRCS := $(wildcard $(SRC_DIR)/pgenlib/*.cc)

OBJS = $(SRCS:%.cpp=%.o) $(PGEN_SRCS:%.cc=%.o)

all : $(EFILE) 

%.o : %.cpp $(HDRS)
	$(CXX) $(CXXFLAGS) $(INCLUDES) -c $< -o $@

%.o : %.cc
	$(CXX) $(CXXFLAGS) -c $< -o $@

$(EFILE) : $(OBJS)
	$(CXX) $(CXXFLAGS) -o $(EFILE) $(OBJS) $(LIBS)

.PHONY: clean
clean: 
	rm -r $(EFILE) $(OBJS)

