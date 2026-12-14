CXXFLAGS=-std=c++17 -O2 -DNDEBUG -DEIGEN_DONT_PARALLELIZE -Iinclude -I$(EIGEN_DIR)
HEADERS=$(wildcard include/v50/*.hpp)
OBJECTS=$(patsubst src/%.cpp,build/%.o,$(wildcard src/*.cpp)) build/water.o
build/%.o: src/%.cpp $(HEADERS)
	$(CXX) $(CXXFLAGS) -c $< -o $@
build/water.o: water.cpp $(HEADERS)
	$(CXX) $(CXXFLAGS) -c $< -o $@
water: $(OBJECTS)
	$(CXX) $(CXXFLAGS) $^ -ldl -o $@
