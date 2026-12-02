/*
 * EvaluatorF.cpp
 *
 *  Created on: 31 may. 2021
 *      Author: iaraya
 */

#include "EvaluatorF.h"

namespace imrt {

int EvaluatorF::n_evaluations=0;

double EvaluatorF::eval(const Plan& p){
	fm_structure.computeFM(p);
	return incremental_eval();
}

double EvaluatorF::incremental_eval(){
	F=0.0;
	for(int o=0; o<FM.size(); o++){
		double pen=0.0;
		for(int k=0; k<FM[o].size(); k++){
			if(FM[o][k] < Zmin[o] )
				 pen += w[o] * ( pow(Zmin[o]-FM[o][k], 2) );
			if(FM[o][k] > Zmax[o] )
				 pen += w[o] * ( pow(FM[o][k]-Zmax[o], 2) );
		}
		F+=pen/FM[o].size();
	}
	n_evaluations++;
	return F;
}

double EvaluatorF::get_delta_eval(const DeltaFM& deltaFM) const{
  double delta_F=0.0;
  for(int o=0; o<deltaFM.size(); o++){
    double pen=0.0;
    for(auto& kk:deltaFM[o]){
        int k=kk.first;
        double delta = kk.second;
        //with the change in the dose of a voxel we can incrementally modify the value of F
        if(FM[o][k] < Zmin[o] && FM[o][k] + delta < Zmin[o]) //update the penalty
            pen += w[o]*delta*(delta+2*(FM[o][k]-Zmin[o]));
        else if(FM[o][k] < Zmin[o]) //the penalty disappears
            pen -=  w[o] * ( pow(Zmin[o]-FM[o][k], 2) );
        else if(FM[o][k] + delta < Zmin[o]) //the penalty appears
            pen +=  w[o] * ( pow(Zmin[o]-(FM[o][k]+delta), 2) );

        if(FM[o][k] > Zmax[o] && FM[o][k] + delta > Zmax[o]) //update the penalty
            pen += w[o]*delta*(delta+2*(-Zmax[o] + FM[o][k]));
        else if(FM[o][k] > Zmax[o]) //the penalty disappears
            pen -=  w[o] * ( pow(FM[o][k]-Zmax[o], 2) );
        else if(FM[o][k] + delta > Zmax[o]) //the penalty appears
            pen +=  w[o] * ( pow(FM[o][k]+delta - Zmax[o], 2) );
    }
    delta_F += pen/(double) FM[o].size();
  }
  return delta_F;
}

double EvaluatorF::get_delta_eval(list< pair< int, double > >& changes, double angle) const{
  return get_delta_eval(fm_structure.compute_deltaFM(changes,angle));
}

double EvaluatorF::incremental_eval(list< pair< int, double > >& changes, double angle){
	const DeltaFM& deltaFM = fm_structure.compute_deltaFM(changes,angle);
	double deltaF = get_delta_eval(deltaFM);
	fm_structure.updateFM(deltaFM);
	F+=deltaF;
	return F;
}

}
