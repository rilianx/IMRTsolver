/*
 * Plan.cpp
 *
 *  Created on: 1 ago. 2018
 *      Author: leslie
 */

#include <iostream>
#include "Plan.h"

namespace imrt {

Plan::Plan(const Collimator& collimator, const list<int>& angles, int max_apertures, int max_intensity, int initial_intensity) {
  cout << "##Initilizing plan."<< endl;
  cout << "Stations:" << angles.size() << endl;
  for (int angle : angles)
    stations.push_back(new Station(collimator, angle, max_apertures, max_intensity, initial_intensity));
}

Plan::Plan(const Plan &p) { copy_stations(p); }

Plan& Plan::operator=(const Plan& p){
  if(this != &p){
    clear();
    copy_stations(p);
  }
  return *this;
}

Plan::~Plan() { clear(); }

void Plan::copy_stations(const Plan& p){
  for (Station* s : p.stations)
    stations.push_back(new Station(*s));
}

void Plan::clear(){
  for (Station* s : stations) delete s;
  stations.clear();
}

string Plan::toStringIntensities () const {
  string solution_str="";
  for (Station* s : stations)
    solution_str += s->toStringIntensities();
  return(solution_str);
}

}
