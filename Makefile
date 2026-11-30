CXX := g++
NVCC := nvcc

CXXFLAGS := -Wall -Wextra -Wpedantic
NVCCFLAGS := -Xcompiler "-Wall -Wextra -Wpedantic"

SRC := main.cpp InputReading/inputReading.cpp CPU/CPUTrie.cpp GPU/GPUTrie.cpp
OBJ := $(SRC:.cpp=.o)
CU_OBJ := GPU/GPUTrie.o

TARGET := HammingOne


all: $(TARGET)

$(TARGET): $(OBJ)
	$(NVCC) $(NVCCFLAGS) -o $@ $^

main.o: main.cpp
	$(CXX) $(CXXFLAGS) -include cuda_runtime.h -c $< -o $@

%.o: %.cpp
	$(CXX) $(CXXFLAGS) -c $< -o $@

%.o: %.cu
	$(NVCC) $(NVCCFLAGS) -c $< -o $@

-include $(OBJ:.o=.d)

clean:
	rm -f $(OBJ) $(OBJ:.o=.d) $(TARGET)

.PHONY: all clean