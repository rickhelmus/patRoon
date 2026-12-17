#ifndef SPLASH_H
#define SPLASH_H

#include <string>
#include <utility>
#include <vector>

namespace splash_cpp {
std::string splashIt(const std::vector<std::pair<double, double> > &spectrum, char spectrum_type);
std::string splashIt(const std::string &spectrum_string, char spectrum_type);
}

#endif
