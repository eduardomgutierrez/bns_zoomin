HEADERS = $(wildcard src/*.hpp)
SOURCES = src/chebyshev.cpp src/clock.cpp src/vecpotential.cpp
OBJECTS = $(SOURCES:.cpp=.o)

CPPFLAGS = -I/usr/include/eigen3/
CXXFLAGS ?= -O3 -fopenmp

CXXFLAGS += $(shell gsl-config --cflags)
LIBS += $(shell gsl-config --libs)

.PHONY: clean

all: homotopy vecpotential

homotopy: $(OBJECTS) $(HEADERS) src/homotopy.cpp
	g++ -o homotopy $(CXXFLAGS) $(CPPFLAGS) $(OBJECTS) src/homotopy.cpp $(LIBS)

vecpotential: $(OBJECTS) $(HEADERS) src/vecpotential.cpp
	g++ -o elliptic $(CXXFLAGS) $(CPPFLAGS) $(OBJECTS) src/elliptic.cpp $(LIBS)

bench_interp: $(OBJECTS) $(HEADERS) src/bench_interp.cpp
	g++ -o bench_interp $(CXXFLAGS) $(CPPFLAGS) $(OBJECTS) src/bench_interp.cpp $(LIBS)

test_chebyshev: $(OBJECTS) $(HEADERS) src/test_chebyshev.cpp
	g++ -o test_chebyshev $(CXXFLAGS) $(OBJECTS) src/test_chebyshev.cpp $(LIBS)

test_curl: $(OBJECTS) $(HEADERS) src/test_curl.cpp
	g++ -o test_curl $(CPPFLAGS) $(CXXFLAGS) $(OBJECTS) src/test_curl.cpp $(LIBS)

test_filter: $(OBJECTS) $(HEADERS) src/test_filter.cpp
	g++ -o test_filter $(CPPFLAGS) $(CXXFLAGS) $(OBJECTS) src/test_filter.cpp $(LIBS)

test_homotopy: $(OBJECTS) $(HEADERS) src/test_homotopy.cpp
	g++ -o test_homotopy $(CPPFLAGS) $(CXXFLAGS) $(OBJECTS) src/test_homotopy.cpp $(LIBS)

test_interp: $(OBJECTS) $(HEADERS) src/test_interp.cpp
	g++ -o test_interp $(CXXFLAGS) $(OBJECTS) src/test_interp.cpp $(LIBS)

test_solver: $(OBJECTS) $(HEADERS) src/test_solver.cpp
	g++ -o test_solver $(CPPFLAGS) $(CXXFLAGS) $(OBJECTS) src/test_solver.cpp $(LIBS)

$(OBJECTS): $(SOURCES) $(HEADERS)

test: test_chebyshev test_curl test_filter test_homotopy test_interp test_solver
	./test_chebyshev
	./test_curl
	./test_filter
	./test_homotopy
	./test_interp
	./test_solver

clean:
	@rm -f $(OBJECTS)
	@rm -f test_chebyshev
	@rm -f test_curl
	@rm -f test_interp
	@rm -f test_filter
	@rm -f test_homotopy
	@rm -f test_solver
	@rm -f bench_interp
	@rm -f elliptic
	@rm -f homotopy
	@rm -f *.bin