add_executable(deterministic_neighbours_fixture
               deterministic_neighbours_fixture.cpp)
target_link_libraries(deterministic_neighbours_fixture PRIVATE roofer-core)
add_test(NAME deterministic-neighbours
         COMMAND deterministic_neighbours_fixture)
