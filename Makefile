CXX      = g++
CXXFLAGS = -O2 -std=c++17 -Wall
SRCS     = $(wildcard src/*.cpp)
HDRS     = $(wildcard src/*.h)

partitioner: $(SRCS) $(HDRS)
	$(CXX) $(CXXFLAGS) -o $@ $(SRCS)

clean:
	rm -f partitioner

.PHONY: clean
