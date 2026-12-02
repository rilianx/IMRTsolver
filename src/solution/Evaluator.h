/*
 * Evaluator.h
 *
 *  Created on: 8 may. 2018
 *      Author: iaraya
 */

#include <unordered_map>
#include <vector>
#include <list>
#include <iostream>
#include <algorithm>

#include "Plan.h"
#include "Volume.h"
#include "Matrix.h"
#include "Station.h"

#ifndef Evaluator_H_
#define Evaluator_H_

using namespace std;
using namespace maths;

namespace imrt {

class Plan;

// deltaFM[o] = list of (voxel k, dose change) for organ o, sorted by k
typedef vector< vector< pair<int, double> > > DeltaFM;

/* Dose distribution (fluence map) of every organ, shared by all the evaluators.
 * FM[o][k]: dose received by voxel k of organ o.
 */
class FluenceMap{
public:
	FluenceMap(vector<Volume>& volumes, const Collimator& collimator);

	// Compute the dose distribution from scratch
	void computeFM(const Plan& p);

	// Dose changes produced by a list of changes (beamlet, delta intensity) in a station (angle).
	// The returned reference is valid until the next call.
	const DeltaFM& compute_deltaFM(const list< pair< int, double > >& changes, double angle) const;
	const DeltaFM& get_deltaFM() const {return deltaFM;}

	void updateFM(const DeltaFM& deltaFM);

	const vector< vector<double> >& getFM() const {return FM;}

	// sparse deposition of organ o for the angle (NULL if none)
	const SparseDeposition* getDeposition(int angle, int o) const { return beamlet2voxels.at(angle)[o]; }
	int getNbOrgans() const { return nb_organs; }
	vector<int> getAngles() const { vector<int> a; for(auto& x : beamlet2voxels) a.push_back(x.first); return a; }

	vector< vector<double> > FM;

private:
	vector<Volume>& volumes;
	int nb_organs;
	vector<int> nb_voxels;

	// beamlet2voxels[angle][o]: sparse deposition of organ o for the angle (NULL if none)
	unordered_map< int, vector<const SparseDeposition*> > beamlet2voxels;

	mutable DeltaFM deltaFM;
	// workspace for compute_deltaFM
	mutable vector< vector<double> > acc;
	mutable vector< vector<char> > touched;
	mutable vector<int> keys_ws;
};

/* Abstract Evaluator
 */
class Evaluator{
public:
	Evaluator(FluenceMap& fm_structure, vector<double> w, vector<double> Zmin,
	          vector<double> Zmax) : fm_structure(fm_structure), FM(fm_structure.getFM()),
	          w(w), Zmin(Zmin), Zmax(Zmax) { };

	virtual ~Evaluator() { }

	FluenceMap& fm_structure;
	const vector< vector<double> >& FM;
	vector<double> w;
	vector<double> Zmin;
	vector<double> Zmax;

	// Compute the fluence map of the plan and evaluate it
	virtual double eval(const Plan& p)=0;

	// Evaluate the current fluence map
	virtual double incremental_eval()=0;

	// Update the fluence map with the changes and evaluate it
	virtual double incremental_eval(list< pair< int, double > >& changes, double angle)=0;

	double get_delta_eval(int angle, int b, double delta_intensity) const{
		list< pair< int, double > > changes;
		changes.push_back(make_pair(b,delta_intensity));
		return get_delta_eval(changes, angle);
	}

	// Change in the evaluation produced by the changes (the fluence map is not modified)
	virtual double get_delta_eval(list< pair< int, double > >& changes, double angle) const=0;
	// Change in the evaluation produced by the dose changes (the fluence map is not modified)
	virtual double get_delta_eval(const DeltaFM& deltaFM) const=0;

	// Last computed evaluation
	virtual double get_evaluation()=0;

	const vector< vector<double> >& get_FM(){return FM;}
};

} /* namespace imrt */

#endif
