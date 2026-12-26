CXX ?= c++
CPPFLAGS += -I../../cpp/src -I../../cpp/include -I/usr/include/eigen3
CXXFLAGS = -O3 -DNDEBUG -std=c++20 -pthread -Wall -Wextra -MMD -MP -fPIC

.PHONY: all test
all: build/replay.so

build/replay.so: replay.cpp verify.hpp Makefile
	mkdir -p build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -shared $< -o $@

test: all
	$(abspath ../../.venv/bin/python) -B test_study.py

-include build/replay.d
