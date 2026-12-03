/*
 * Plan.h
 *
 *  Created on: 7 may. 2018
 *      Author: iaraya
 */

#ifndef PLAN_H_
#define PLAN_H_

#include <list>
#include "Station.h"

namespace imrt {

/* An IMRT plan: a list of stations, one for each angle of the beam angle configuration */
class Plan {
public:
  Plan(const Collimator& collimator, const list<int>& angles, int max_apertures, int max_intensity, int initial_intensity=-1);
  Plan(const Plan &p);
  Plan& operator=(const Plan& p);
  ~Plan();

  const list<Station*>& get_stations() const { return stations; }

  Station* get_station(int i) const{
    auto s = stations.begin();
    advance(s,i);
    return *s;
  }

  int getNStations () const { return stations.size(); }

  string toStringIntensities () const;

private:
  list<Station*> stations;
  void copy_stations(const Plan& p);
  void clear();
};

} /* namespace imrt */

#endif /* PLAN_H_ */
