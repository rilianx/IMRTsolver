/*
 * EvaluatorF.h
 *
 *  Created on: 8 may. 2018
 *      Author: iaraya
 */

#ifndef EvaluatorF_H_
#define EvaluatorF_H_

#include <cmath>
#include "Evaluator.h"

namespace imrt {

/* The Evaluator F
 *
 * Quadratic penalty function: it penalizes voxels with doses larger than Zmax
 * (healthy organs) and smaller than Zmin (tumor), weighted by w and averaged
 * per organ.
 */
class EvaluatorF : public Evaluator{
public:
	EvaluatorF(FluenceMap& fm_structure, vector<double> w,
	           vector<double> Zmin, vector<double> Zmax) :
		Evaluator(fm_structure,w,Zmin,Zmax), F(0.0) { }

	virtual ~EvaluatorF() { }

	virtual double eval(const Plan& p);
	virtual double incremental_eval();
	virtual double incremental_eval(list< pair< int, double > >& changes, double angle);
	virtual double get_delta_eval(list< pair< int, double > >& changes, double angle) const;
	virtual double get_evaluation(){ return F; }

	static int n_evaluations;
	double F;

private:
	double get_delta_eval(const DeltaFM& deltaFM) const;
};

} /* namespace imrt */

#endif
