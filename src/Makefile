CXX ?= g++
CXXFLAGS ?= -O2 -std=c++17 -pthread

SRC = main.cpp basecalling.cpp streaming.cpp clustering.cpp decoding.cpp

decobase: $(SRC) $(wildcard *.h)
	$(CXX) $(CXXFLAGS) -o $@ $(SRC)

clean:
	rm -f decobase
