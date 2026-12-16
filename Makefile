CXX      = g++
CXXFLAGS = -O2 -std=c++17 -Wall
SRCS     = $(wildcard src/*.cpp)

partitioner: $(SRCS) $(wildcard src/*.h)
	$(CXX) $(CXXFLAGS) -o $@ $(SRCS)

debug: CXXFLAGS = -O0 -g -std=c++17 -Wall -DDEBUG_CHECK -fsanitize=address,undefined
debug: partitioner

clean:
	rm -f partitioner
