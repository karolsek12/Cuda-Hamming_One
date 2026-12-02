CXX := g++
NVCC := nvcc

CXXFLAGS := -Wall -Wextra -Wpedantic
NVCCFLAGS := -Xcompiler "-Wall -Wextra"

SRC := main.cpp InputReading/inputReading.cpp CPU/CPUTrie.cpp GPU/GPUTrie.cpp GPU/GPUExtra.cpp Verbose/verbose.cpp 
OBJ := $(SRC:.cpp=.o)
CU_OBJ := GPU/GPUTrie.o GPU/GPUExtra.o

TARGET := HammingOne


all: $(TARGET)

$(TARGET): $(OBJ)
	$(NVCC) $(NVCCFLAGS) -o $@ $^

main.o: main.cpp
	$(NVCC) $(NVCCFLAGS) -c $< -o $@

%.o: %.cpp
	$(NVCC) $(NVCCFLAGS) -c $< -o $@

%.o: %.cu
	$(NVCC) $(NVCCFLAGS) -c $< -o $@

-include $(OBJ:.o=.d)

clean:
	rm -f $(OBJ) $(OBJ:.o=.d) $(TARGET)

.PHONY: all clean