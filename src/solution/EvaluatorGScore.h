/*
 * EvaluatorGScore.h
 *
 *  Created on: 1 june 2021
 *      Author: iaraya
 */

#ifndef EvaluatorGS_H_
#define EvaluatorGS_H_

#include <cmath>
#include "Evaluator.h"

namespace imrt {

/* A dose-volume criterion of the global score.
 *
 *  D x organ min max weight
 *     D:     dose received by at least x% of the voxels of the organ (D00 = max dose)
 *     Dmean: mean dose of the organ (x is ignored)
 *     Dlow:  mean dose of the (100-x)% coldest voxels (smooth version of D x, Dlow x <= D x)
 *     Dhigh: mean dose of the x% hottest voxels (smooth version of D x for upper bounds, Dhigh x >= D x)
 *  A criterion preceded by '!' in the score file is a hard upper bound (it counts for admissibility).
 *  An organ criterion preceded by '@' counts only once the plan is admissible (lexicographic: it does not
 *  compete with the tumor coverage while the plan is not admissible; GS_RELU already does it for every organ).
 *  Tumor criteria have min>0 (lower bound), organ criteria have max>0 (upper bound).
 */
class Score{
public:
    enum Type{D, Dmean, Dlow, Dhigh};

    Score(Type t, double x, int organ, double min_value, double max_value, double weight) :
        t(t), x(x), organ(organ), weight(weight), max_value(max_value), min_value(min_value) { }

    Type t;
    double x;
    int organ;
    double weight;
    double max_value=0.0;
    double min_value=0.0;
    // hard upper bound: violating it makes the plan non admissible
    bool hard=false;
    // only counted when the plan is admissible
    bool after_admissible=false;

    // value of the criterion in the last evaluated dose distribution
    mutable double value=0.0;
};


/* The Global Score evaluator.
 *
 * A plan is admissible if every tumor criterion reaches its minimum value.
 * Types (see compute_gscore):
 *   GS:         sum_organs w*v/max + sum_tumor w*min/v
 *   GS2:        like GS, but the tumor terms vanish once the plan is admissible
 *   GS_SQUARED: like GS with squared ratios
 *   GS_RELU:    tumor: w*max(min/v-1, 0); organs (only if admissible): w*(v/max-1)
 * Non admissible plans are penalized with +1.
 */
class EvaluatorGS : public Evaluator{
public:
    enum Type{GS, GS2, GS_RELU, GS_SQUARED};

    EvaluatorGS(FluenceMap& fm_structure, vector<double> w, vector<double> Zmin,
                vector<double> Zmax, list<Score> scores, Type t) :
        Evaluator(fm_structure,w,Zmin,Zmax), scores(scores), type(t), gs(0.0),
        sum(FM.size(), 0.0), scratch(FM.size()), needs_order(FM.size(), false) {
        for(const Score& s : scores){
            if(s.organ<0 || s.organ>=FM.size())
                throw invalid_argument("score refers to a non existing organ: "+to_string(s.organ));
            if(s.t!=Score::Dmean) needs_order[s.organ]=true;
        }
    }

    virtual ~EvaluatorGS() { }

    virtual double eval(const Plan& p){
        fm_structure.computeFM(p);
        return incremental_eval();
    }

    virtual double incremental_eval(){
        for(int o=0; o<FM.size(); o++){
            long double s=0.0;
            for(double d : FM[o]) s+=d;
            sum[o]=s;
        }
        gs = eval_with(NULL);
        return gs;
    }

    virtual double incremental_eval(list< pair< int, double > >& changes, double angle){
        fm_structure.updateFM(fm_structure.compute_deltaFM(changes,angle));
        return incremental_eval();
    }

    virtual double get_delta_eval(list< pair< int, double > >& changes, double angle) const {
        return eval_with(&fm_structure.compute_deltaFM(changes,angle)) - gs;
    }

    virtual double get_delta_eval(const DeltaFM& deltaFM) const {
        return eval_with(&deltaFM) - gs;
    }

    virtual double get_evaluation(){ return gs; }

    list<Score> scores;
    Type type;

private:
    double gs;

    // sum of the doses of each organ in the current FM
    vector<long double> sum;
    // workspace for computing order statistics
    mutable vector< vector<double> > scratch;
    vector<bool> needs_order;

    // dose received by at least x% of the voxels (v is reordered)
    static double computeD(vector<double>& v, double x){
        int idx = (v.size()-1)*(1.0-x/100.0);
        std::nth_element(v.begin(), v.begin()+idx, v.end());
        return v[idx];
    }

    // mean of the (100-x)% coldest voxels (v is reordered)
    static double computeDlow(vector<double>& v, double x){
        int idx = (v.size()-1)*(1.0-x/100.0);
        std::nth_element(v.begin(), v.begin()+idx, v.end());
        long double s=0.0;
        for(int i=0; i<=idx; i++) s+=v[i];
        return s/(idx+1);
    }

    // mean of the x% hottest voxels (v is reordered)
    static double computeDhigh(vector<double>& v, double x){
        int idx = (v.size()-1)*(1.0-x/100.0);
        std::nth_element(v.begin(), v.begin()+idx, v.end());
        long double s=0.0;
        for(int i=idx; i<v.size(); i++) s+=v[i];
        return s/(v.size()-idx);
    }

    // Evaluate FM + deltaFM (deltaFM=NULL: current FM)
    double eval_with(const DeltaFM* deltaFM) const {
        for(int o=0; o<FM.size(); o++){
            if(!needs_order[o]) continue;
            scratch[o] = FM[o];
            if(deltaFM) for(auto& kd : (*deltaFM)[o]) scratch[o][kd.first] += kd.second;
        }

        for(const Score& score : scores){
            int o = score.organ;
            if(score.t == Score::D)
                score.value = computeD(scratch[o], score.x);
            else if(score.t == Score::Dlow)
                score.value = computeDlow(scratch[o], score.x);
            else if(score.t == Score::Dhigh)
                score.value = computeDhigh(scratch[o], score.x);
            else{
                long double s = sum[o];
                if(deltaFM) for(auto& kd : (*deltaFM)[o]) s += kd.second;
                score.value = s / FM[o].size();
            }
        }
        return compute_gscore();
    }

    double compute_gscore() const{
        //the solution is admissible if the tumor is not under-irradiated
        //and the hard upper bounds are satisfied
        bool admissible = true;
        for(const Score& score : scores){
            if(score.min_value && score.value < score.min_value)
                admissible=false;
            if(score.hard && score.value > score.max_value)
                admissible=false;
        }

        double s=0.0;
        for(const Score& score : scores){
            if(score.max_value>0.0){ //organs
                if(score.after_admissible && !admissible) continue;
                double r = score.value/score.max_value;
                if(type==GS || type==GS2) s+=score.weight * r;
                else if(type==GS_SQUARED) s+=score.weight * r*r;
                else if(type==GS_RELU && admissible) s+=score.weight * (r-1.0);
                else if(type==GS_RELU && score.hard) s+=score.weight * max(r-1.0, 0.0);
            }else{ //tumor
                double r = score.min_value/score.value;
                if(type==GS || (type==GS2 && !admissible)) s+=score.weight * r;
                else if(type==GS_SQUARED) s+=score.weight * r*r;
                else if(type==GS_RELU) s+=score.weight * max(r-1.0, 0.0);
            }
        }
        if(!admissible) s+=1.0;
        return s;
    }
};

} /* namespace imrt */

#endif
