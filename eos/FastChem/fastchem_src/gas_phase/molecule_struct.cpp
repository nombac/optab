/*
* This file is part of the FastChem code (https://github.com/exoclime/fastchem).
* Copyright (C) 2022 Daniel Kitzmann, Joachim Stock
*
* FastChem is free software: you can redistribute it and/or modify
* it under the terms of the GNU General Public License as published by
* the Free Software Foundation, either version 3 of the License, or
* (at your option) any later version.
*
* FastChem is distributed in the hope that it will be useful,
* but WITHOUT ANY WARRANTY; without even the implied warranty of
* MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
* GNU General Public License for more details.
*
* You find a copy of the GNU General Public License in the main
* FastChem directory under <license.md>. If not, see
* <http://www.gnu.org/licenses/>.
*/


#include "../fastchem_constants.h"
#include "../species_struct.h"

#include <iostream>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <boost/math/interpolators/cardinal_cubic_b_spline.hpp>
#include <cmath>
#include <limits>


namespace fastchem {


// The old Optab input stores ln K on a uniform T or log10(T) grid.
struct EquilibriumTable
{
  double start, step;
  bool logarithmic;
  std::vector<double> values;
  boost::math::interpolators::cardinal_cubic_b_spline<double> spline;

  explicit EquilibriumTable(const std::string& path)
  {
    std::ifstream file(path);
    std::string line, scale, extra;
    if (!std::getline(file, line))
      throw std::runtime_error("Cannot read ln K table: " + path);
    std::istringstream header(line);
    if (!(header >> start >> step) || !std::isfinite(start) || !std::isfinite(step) || step <= 0)
      throw std::runtime_error("Invalid ln K grid: " + path);
    logarithmic = bool(header >> scale);
    if ((logarithmic && scale != "log") || (header >> extra) || (!logarithmic && start <= 0))
      throw std::runtime_error("Invalid ln K scale: " + path);
    while (file >> std::ws && !file.eof())
    {
      double value;
      if (!(file >> value) || !std::isfinite(value))
        throw std::runtime_error("Invalid ln K value: " + path);
      values.push_back(value);
    }
    if (!file.eof() || file.bad() || values.size() < 5)
      throw std::runtime_error("Incomplete ln K table: " + path);
    spline = decltype(spline)(values.begin(), values.end(), start, step);
  }

  double evaluate(double t, const std::string& name) const
  {
    if (!std::isfinite(t) || t <= 0)
      throw std::runtime_error("Invalid temperature for " + name);
    const double x = logarithmic ? std::log10(t) : t;
    const double u = (x-start)/step;
    const double node = std::round(u);
    const double tol = 16*std::numeric_limits<double>::epsilon()*(1+std::abs(x)+std::abs(start));
    if (node >= 0 && node < values.size() && std::abs(x-(start+node*step)) <= tol)
      return values[static_cast<size_t>(node)];
    if (!(u >= 0 && u <= values.size()-1))
      throw std::runtime_error("Temperature outside ln K table for " + name + ": " + std::to_string(t));
    const double value = spline(x);
    if (!std::isfinite(value)) throw std::runtime_error("Invalid interpolated ln K for " + name);
    return value;
  }
};

void Molecule::readEquilibriumTable(const std::string& path)
{
  table = std::make_shared<EquilibriumTable>(path);
}

//Calculates the mass action constant, see Paper I, Eq. (2.9)
//Change this function if you want to implement your own parametrisation
void Molecule::calcMassActionConstant(const double temperature)
{
  double log_K = table ? table->evaluate(temperature, symbol)
                    : mass_action_coeff[0]/temperature
                    + mass_action_coeff[1]*std::log(temperature)
                    + mass_action_coeff[2]
                    + mass_action_coeff[3]*temperature
                    + mass_action_coeff[4]*temperature * temperature;
  
  //adjusting log_K from its standard pressure (1 bar = 1e-6 dyn cm-2) to the actual pressure 
  const double pressure_scaling = 1.0e-6 * CONST_K * temperature;
  mass_action_constant = log_K - sigma * std::log(pressure_scaling);
}



//Check for the number density of molecules
void Molecule::checkN(
  const double& min_limit, const double log_gas_density)
{
  if (this->log_number_density < static_cast<double>(LOG_DENSITY_FLOOR))
    this->log_number_density = static_cast<double>(LOG_DENSITY_FLOOR);

  if (this->log_number_density > log_gas_density)
    this->log_number_density = log_gas_density;

  this->number_density = safeExp(this->log_number_density);
}


//Compute log(n_i) = mac + sum_l nu_il * y_l (pure log-space arithmetic)
void Molecule::calcLogNumberDensity(const std::vector< Element >& elements)
{
  this->log_number_density = mass_action_constant;

  for (auto i : element_indices)
    this->log_number_density += stoichiometric_vector[i] * elements[i].log_number_density;
}


void Molecule::calcNumberDensity(const std::vector< Element >& elements)
{
  calcLogNumberDensity(elements);
  this->number_density = safeExp(this->log_number_density);
}



}
