add_executable(test_formula test_formula.cpp)
target_link_libraries(test_formula PRIVATE GEMSGUI-static)
add_test(NAME test_formula COMMAND test_formula)
