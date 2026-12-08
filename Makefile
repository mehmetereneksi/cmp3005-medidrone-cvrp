# CMP 3005 - Analysis of Algorithms Term Project
# Author: Mehmet Eren Eksi (2364932) | Team Seed: 4932

CXX      := g++
CXXFLAGS := -std=c++17 -O2 -Wall -Wextra -Iinclude
SRCS     := src/instance.cpp src/solution.cpp src/clarke_wright.cpp \
            src/exact_solver.cpp src/ga.cpp src/tabu_search.cpp \
            src/plotter.cpp src/experiments.cpp src/main.cpp
TARGET   := cvrp_solver

all: $(TARGET)

$(TARGET): $(SRCS)
	$(CXX) $(CXXFLAGS) $(SRCS) -o $(TARGET)

demo: $(TARGET)
	./$(TARGET) --demo

task6: $(TARGET)
	./$(TARGET) --task6

task7: $(TARGET)
	./$(TARGET) --task7

run-all: $(TARGET)
	./$(TARGET) --all

clean:
	rm -f $(TARGET) $(TARGET).exe *.o
