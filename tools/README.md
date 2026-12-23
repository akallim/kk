Stand-alone tests of the C++ engine (no R needed), run from this folder:

    g++ -std=c++17 -O1 -g -fsanitize=address,undefined test_core.cpp ../src/core.cpp -o test_core
    ./test_core 20

They check every method x boundary for crashes, memory errors, cells burned
outside the study area, fire sizes and termination.
