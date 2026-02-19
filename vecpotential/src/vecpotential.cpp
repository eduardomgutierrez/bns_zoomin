#include <cstdio>
#include <cstring>

#include "vecpotential.hpp"

#ifndef NPOINTS
#define NPOINTS (15)
#endif

using namespace std;

// Google AI generated
int find_token_index(char const *str, char const *token) {
  char *str_copy = strdup(str);

  char *current_token = strtok(str_copy, " ");
  int index = 0;
  while (current_token != NULL) {
    if (strcmp(current_token, token) == 0) {
      free(str_copy);
      return index;
    }
    current_token = strtok(NULL, " ");
    index++;
  }

  free(str_copy);
  return -1;
}

void print_line() {
  for (int c = 0; c < 79; ++c) {
    putc('-', stdout);
  }
  putc('\n', stdout);
}