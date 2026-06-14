CXX = g++

# GSL via gsl-config (works on Homebrew and Linux installs)
GSL_CFLAGS := $(shell gsl-config --cflags)
GSL_LIBS   := $(shell gsl-config --libs)

# OpenMP: Homebrew's libomp on macOS (Apple clang needs -Xpreprocessor),
# otherwise plain -fopenmp on a real GCC.
OMP_PREFIX := $(shell brew --prefix libomp 2>/dev/null)
ifneq ($(OMP_PREFIX),)
  OMP_CFLAGS = -Xpreprocessor -fopenmp -I$(OMP_PREFIX)/include
  OMP_LIBS   = -L$(OMP_PREFIX)/lib -lomp
else
  OMP_CFLAGS = -fopenmp
  OMP_LIBS   = -fopenmp
endif

CPPFLAGS = $(GSL_CFLAGS) $(OMP_CFLAGS) -O3 -Wall
LDFLAGS  =
LIBS     = $(GSL_LIBS) $(OMP_LIBS)

TARGET = inferRho
OBJS = main.o graph.o chain.o

%.o:	%.cpp %.h
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) -c -o $@ $<

$(TARGET): $(OBJS)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) -o $@ $(OBJS) $(LDFLAGS) $(LIBS)

# Standalone differential test for the AncMaterial segment-list representation.
test_ancmaterial: test_ancmaterial.cpp graph.cpp graph.h
	$(CXX) $(CPPFLAGS) -o $@ test_ancmaterial.cpp graph.cpp $(LDFLAGS) $(LIBS)

clean:
	-rm -f $(TARGET) $(OBJS) test_ancmaterial *.il
