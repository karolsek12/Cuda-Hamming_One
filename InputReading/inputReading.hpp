#pragma once

#include "../global.hpp"

#define MAX 1000 //wielkosc buforu wykorzystywanego do odczytu pliku
#define CR 0x0D //wartosc znaku carriage return
#define LR 0x0A //wartosc znaku line feed
#define SPACE_BETWEEN 2 //pozycja ostatniego znaku na danej linii + SPACE_BETWEEN = pierwszy znak w nastepnej linii


Codes *ReadInput(FILE* input);