/*
 * Station.h
 *
 *  Created on: 22 may. 2018
 *      Author: leslie
 */

#ifndef STATION_H_
#define STATION_H_

#include <map>
#include <list>
#include <string>

#include "Collimator.h"
#include "tools/Matrix.h"

using namespace std;
using namespace maths;

namespace imrt {

/**
 * A Station: an angle and its intensity matrix I.
 *
 * I(i,j) is the intensity of the beamlet in row i, column j of the collimator grid
 * (-1 if the beamlet is not active for the angle). The apertures are implicit:
 * each distinct positive intensity level corresponds to an aperture, and the number
 * of levels is bounded by max_apertures.
 */
class Station {
public:
  // Initially the active area has a uniform intensity: initial_intensity (default: max_apertures,
  // i.e. all the apertures open with intensity 1)
  Station(const Collimator& collimator, int angle, int max_apertures, int max_intensity=28, int initial_intensity=-1);

  int getAngle() const { return angle; }
  int getNbApertures() const { return max_apertures; }
  int getMaxIntensity() const { return max_intensity; }

  pair<int,int> getPos(int beam) const { return beam2pos.at(beam); }
  int getIntensity(int beam) const{
    pair<int,int> p = getPos(beam);
    return I(p.first,p.second);
  }

  // Set the intensity of a beamlet (the change is added to diff)
  void change_intensity(int i, int j, double intensity, list< pair< int, double > >* diff=NULL);

  // Changes (beamlet, delta) produced by adding delta to every beamlet with the given intensity
  list< pair< int, double > > get_changes_intensity_move(double intensity, double delta) const;
  // Add delta to every beamlet with the given intensity
  list< pair< int, double > > change_intensity(double intensity, double delta);

  // Next/previous intensity that a beamlet can take (I(i,j) if it cannot change)
  double next_intensity(int i, int j) const;
  double prev_intensity(int i, int j) const;

  string toStringIntensities() const;

  Matrix I;

  // intensity level -> number of beamlets with that intensity
  map< int, int > int2nb;

  map <pair<int,int>, int > pos2beam;
  map <int, pair<int,int> > beam2pos;

private:
  const Collimator* collimator;
  int angle;
  int max_apertures;
  int max_intensity;

  int getMaxIntensityRow(int i) const{
    int max=-1;
    for(int j=0;j<I.nb_cols();j++)
      if(I(i,j)>max) max=I(i,j);
    return max;
  }
};

}

#endif /* STATION_H_ */
