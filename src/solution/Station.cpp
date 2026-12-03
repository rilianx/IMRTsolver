/*
 * Station.cpp
 *
 *  Created on: 22 may. 2018
 *      Author: leslie
 */

#include <iostream>
#include "Station.h"

namespace imrt {

Station::Station(const Collimator& collimator, int angle, int max_apertures, int max_intensity, int initial_intensity) :
  I(collimator.getXdim(), collimator.getYdim()), collimator(&collimator), angle(angle),
  max_apertures(max_apertures), max_intensity(max_intensity) {

  for (int b=0; b<collimator.getNangleBeamlets(angle); b++){
    beam2pos[b] = collimator.indexToPos(b, angle);
    pos2beam[beam2pos[b]] = b;
  }

  for (int i=0; i<I.nb_rows(); i++) {
    pair<int,int> range = collimator.getActiveRange(i,angle);
    for (int j=0; j<I.nb_cols(); j++) {
      bool in_range = range.first>=0 && j>=range.first && j<=range.second;
      if (in_range && pos2beam.find(make_pair(i,j)) == pos2beam.end()){
        // a gap in the active range of the row: the position is not a beamlet
        cerr << "warning: angle " << angle << ", row " << i << ": no beamlet in column " << j << endl;
        in_range = false;
      }
      if (in_range) {
        I(i,j)=0;
        change_intensity(i, j, (initial_intensity>0)? initial_intensity : max_apertures);
      } else
        I(i,j)=-1;
    }
  }
}

void Station::change_intensity(int i, int j, double intensity, list< pair< int, double > >* diff ) {
  if (intensity == I(i,j)) return;
  if(diff)
    diff->push_back(make_pair(pos2beam.at(make_pair(i,j)), intensity-I(i,j)));

  if(I(i,j)>0.0){
    if(int2nb[I(i,j)+0.5]==1) int2nb.erase(I(i,j));
    else int2nb[I(i,j)+0.5]--;
  }
  I(i,j)=intensity;
  if(I(i,j)>0.0)
    int2nb[I(i,j)+0.5]++;
}

double Station::next_intensity(int i, int j) const{
  if(I(i,j)==-1 || I(i,j) == max_intensity) return I(i,j);
  if(int2nb.size()==0) return I(i,j) + 1.0;

  if(getMaxIntensityRow(i) == int(I(i,j)+0.5) ||
      (j-1>=0 && I(i,j-1)>I(i,j)) || (j+1<I.nb_cols() && I(i,j+1)>I(i,j)) ){
    //next available intensity
    double ret = -1.0;
    if(I(i,j)==0) ret= int2nb.begin()->first;
    else{
      map< int, int >::const_iterator it = int2nb.find(I(i,j)+0.5); it++;
      if(it!=int2nb.end()) ret= it->first;
    }
    //avoid too large jumps
    if(ret - I(i,j) > 2 && int2nb.size() < max_apertures) ret = I(i,j) + 1.0;
    if(ret!= -1.0) return ret;
  }

  if(int2nb.size() < max_apertures && getMaxIntensityRow(i) == int(I(i,j)+0.5) && I(i,j)<max_intensity)
    return I(i,j) + 1.0;
  return I(i,j);
}

double Station::prev_intensity(int i, int j) const{
  if(I(i,j)<=0) return I(i,j);
  if(j==0 || j==I.nb_cols()-1 || I(i,j-1)<I(i,j) || I(i,j+1)<I(i,j) ){
    //previous available intensity
    map< int, int >::const_iterator it = int2nb.find(I(i,j)+0.5);
    if(it!=int2nb.begin()){
      it--; return it->first;
    }else
      return (int2nb.size() < max_apertures)? int2nb.begin()->first /2 : 0.0;
  }
  return I(i,j);
}

list< pair< int, double > > Station::get_changes_intensity_move(double intensity, double delta) const{
  list< pair< int, double > > changes;
  if(intensity==max_intensity) return changes;
  for (int i=0; i<I.nb_rows();i++)
    for (int j=0; j<I.nb_cols(); j++)
      if(I(i,j)==intensity)
        changes.push_back(make_pair(pos2beam.at(make_pair(i,j)), delta));
  return changes;
}

list< pair< int, double > > Station::change_intensity(double intensity, double delta){
  list< pair< int, double > > diff;
  if(intensity==max_intensity) return diff;
  for (int i=0; i<I.nb_rows();i++)
    for (int j=0; j<I.nb_cols(); j++)
      if(I(i,j)==intensity)
        change_intensity(i, j, I(i,j)+delta, &diff);
  return diff;
}

string Station::toStringIntensities () const{
  string s = "\"s" + to_string(angle) + "\"" + ":" + "  [";
  for (int i=0; i<I.nb_rows();i++) {
    s += "[";
    for (int j=0; j<I.nb_cols(); j++) {
      s = s + to_string((int) I(i,j));
      if(j<I.nb_cols()-1) s+= ",";
    }
    s+= "]";
    if(i<I.nb_rows()-1) s+=",";
  }
  s+="]";
  return(s);
}

}
