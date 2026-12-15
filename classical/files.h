#pragma once
#include <fstream>
#include <stdexcept>
#include <string>
inline std::ifstream checked_input(const std::string& name){
    std::ifstream file(name);
    if(!file) throw std::runtime_error(name);
    return file;
}
inline std::ofstream checked_output(const std::string& name){
    std::ofstream file(name);
    file.exceptions(std::ios::badbit | std::ios::failbit);
    return file;
}
