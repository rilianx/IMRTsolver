/*
 * Collimator.cpp
 *
 *  Created on: 22 may. 2018
 *      Author: leslie
 */

#include <set>
#include <fstream>
#include <sstream>
#include <iostream>
#include <algorithm>
#include <stdexcept>

#include "Collimator.h"

namespace imrt {

Collimator::Collimator(string coord_filename) {
  ifstream coord_file(coord_filename.c_str(), ios::in);
  if (!coord_file)
    throw runtime_error("unable to open coordinates file: " + coord_filename);

  cout << "##Reading collimator coordinates info." << endl;
  vector< pair<int, string> > coord_files;
  string line;
  while (getline(coord_file, line)) {
    if (line.empty()) continue;
    size_t pos = line.find(';');
    coord_files.push_back(make_pair(atoi(line.substr(0, pos).c_str()), line.substr(pos+1)));
  }
  coord_file.close();

  readCoordinates(coord_files);
  setActiveBeamlets();
  cout << "##  Read " << coord_files.size()<< " files."<< endl;
}

// Each line of a coordinate file: beamlet_id \t x \t y
void Collimator::readCoordinates(const vector< pair<int, string> >& coord_files) {
  set<double> xs, ys;
  for (auto& cf : coord_files) {
    int angle = cf.first;
    angles.push_back(angle);
    ifstream myfile(cf.second);
    if (!myfile.is_open())
      throw runtime_error("unable to open coordinates file: " + cf.second);

    string line, linec;
    while (getline (myfile,line)) {
      stringstream ss(line);
      getline (ss,linec,'\t'); //the first number is discarded (beamlet id)
      getline (ss,linec,'\t');
      double x = atof(linec.c_str());
      getline (ss,linec,'\t');
      double y = atof(linec.c_str());
      angle_coord[angle].push_back(make_pair(x,y));
      xs.insert(x); ys.insert(y);
    }
  }
  xcoord.assign(xs.begin(), xs.end());
  ycoord.assign(ys.begin(), ys.end());
  xdim = xcoord.size();
  ydim = ycoord.size();
}

// Active range of columns of each row, for each angle
void Collimator::setActiveBeamlets(){
  for (auto& ac : angle_coord){
    vector<pair<int,int> >& rows = angle_row_beam_active[ac.first];
    for (int j=0; j<xdim; j++) {
      double nmax=-9999999, nmin=9999999;
      bool flag=false;
      for (auto& xy : ac.second) {
        if (xy.first == xcoord[j]) {
          nmin = min(nmin, xy.second);
          nmax = max(nmax, xy.second);
          flag=true;
        }
      }
      if (flag) {
        int selmin = lower_bound(ycoord.begin(), ycoord.end(), nmin) - ycoord.begin();
        int selmax = lower_bound(ycoord.begin(), ycoord.end(), nmax) - ycoord.begin();
        rows.push_back(make_pair(selmin, selmax));
      } else
        rows.push_back(make_pair(-1, -1));
    }
  }
}

int Collimator::getNangleBeamlets(int angle) const {
  return angle_coord.at(angle).size();
}

pair<int,int> Collimator::indexToPos(int index, int angle) const {
  const pair<double,double>& xy = angle_coord.at(angle)[index];
  int posx = lower_bound(xcoord.begin(), xcoord.end(), xy.first) - xcoord.begin();
  int posy = lower_bound(ycoord.begin(), ycoord.end(), xy.second) - ycoord.begin();
  return make_pair(posx, posy);
}

pair<int, int> Collimator::getActiveRange(int x, int angle) const {
  return angle_row_beam_active.at(angle)[x];
}

bool Collimator::isActiveBeamAngle(int x, int y, int angle) const {
  pair<int,int> r = getActiveRange(x, angle);
  return r.first <= y && r.second >= y;
}

int Collimator::getAngle(int i) const{
  auto it = angles.begin();
  advance(it, i);
  return *it;
}

}
