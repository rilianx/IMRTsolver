/*
 * EvaluatorSum.h
 *
 * Weighted sum of evaluators sharing the same fluence map:
 *   eval = sum_i lambda_i * evaluator_i
 * The dose changes of a move are computed once for all the evaluators.
 */

#ifndef EvaluatorSum_H_
#define EvaluatorSum_H_

#include "Evaluator.h"

namespace imrt {

class EvaluatorSum : public Evaluator{
public:
    EvaluatorSum(FluenceMap& fm, vector<Evaluator*> evals, vector<double> lambdas) :
        Evaluator(fm, vector<double>(), vector<double>(), vector<double>()),
        evals(evals), lambdas(lambdas), value(0.0) { }

    virtual double eval(const Plan& p){
        fm_structure.computeFM(p);
        return incremental_eval();
    }

    virtual double incremental_eval(){
        value = 0.0;
        for(int i=0; i<evals.size(); i++) value += lambdas[i]*evals[i]->incremental_eval();
        return value;
    }

    virtual double incremental_eval(list< pair< int, double > >& changes, double angle){
        fm_structure.updateFM(fm_structure.compute_deltaFM(changes,angle));
        return incremental_eval();
    }

    virtual double get_delta_eval(list< pair< int, double > >& changes, double angle) const {
        return get_delta_eval(fm_structure.compute_deltaFM(changes,angle));
    }

    virtual double get_delta_eval(const DeltaFM& deltaFM) const {
        double d = 0.0;
        for(int i=0; i<evals.size(); i++) d += lambdas[i]*evals[i]->get_delta_eval(deltaFM);
        return d;
    }

    virtual double get_evaluation(){ return value; }

private:
    vector<Evaluator*> evals;
    vector<double> lambdas;
    double value;
};

}

#endif
