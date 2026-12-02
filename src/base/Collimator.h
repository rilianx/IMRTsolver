/*
 * Collimator.h
 *
 *  Created on: 22 may. 2018
 *      Author: leslie
 */

#ifndef COLIMADOR_H_
#define COLIMADOR_H_

#include <map>
#include <vector>
#include <list>
#include <string>

using namespace std;

namespace imrt {

/* Geometry of the beamlets of every angle.
 *
 * The beamlets of all the angles are placed on a common grid of
 * xdim rows and ydim columns. For each angle and row, the active
 * beamlets lie in a range of columns [first, second] (-1,-1 if none).
 */
class Collimator {
public:
  // coord_filename: file with lines "angle;file with the beamlet coordinates of the angle"
  Collimator(string coord_filename);

  int getXdim() const { return xdim; }
  int getYdim() const { return ydim; }

  int getNangleBeamlets (int angle) const;

  // range of active columns of row x for the angle
  pair<int, int> getActiveRange(int x, int angle) const;
  bool isActiveBeamAngle(int x, int y, int angle) const;

  // position (row, column) of the beamlet in the grid
  pair<int,int> indexToPos(int index, int angle) const;

  const list<int>& getAngles() const { return angles; }
  int getAngle(int i) const;
  int getNbAngles() const { return angles.size(); }

private:
  // sorted x and y coordinates of the grid
  vector<double> xcoord;
  vector<double> ycoord;
  int xdim, ydim;

  list<int> angles;
  // (x,y) coordinates of the beamlets of each angle
  map<int, vector<pair<double,double> > > angle_coord;
  // active range of each row for each angle
  map<int, vector<pair<int,int> > > angle_row_beam_active;

  void readCoordinates(const vector< pair<int, string> >& coord_files);
  void setActiveBeamlets();
};

}

#endif /* COLIMADOR_H_ */
