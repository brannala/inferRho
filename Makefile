CXX = g++
CPPFLAGS = -I/usr/local/lib/include/gsl -O3 -fopenmp -Wall
LDFLAGS  = -L/usr/local/lib/include/gsl 
LIBS = /usr/local/lib/libgsl.a 

TARGET = inferRho
OBJS = main.o graph.o chain.o

%.o:    %.cpp %.h %.c
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) -c -o $@ $<

$(TARGET): $(OBJS)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) -o $@ $(OBJS) $(LDFLAGS) $(LIBS)

clean: 
	-rm -f $(TARGET) $(OBJS) *.il 
