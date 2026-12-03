/*
 *  ILS.h
 *
 *  Created on: 1 ago. 2018
 *      Author: leslie
 */

#ifndef ILS_H_
#define ILS_H_

#include <ctime>
#include <limits>
#include <fstream>
#include <vector>
#include <map>
#include <tuple>
#include <unordered_map>
#include <cmath>

#include "Plan.h"
#include "Evaluator.h"
#include "EvaluatorGScore.h"

namespace imrt {

/* A move of the intensity-based local search.
 *
 *  type=BEAMLET: changes the intensity of one beamlet to the next/previous
 *                available intensity (neighborhood "aperture")
 *  type=LEVEL:   adds +1/-1 to every beamlet with a given intensity level
 *                (neighborhood "intensity"). level=0 creates a new level from 0,
 *                level=l>0 refers to the l-th smallest intensity of the station.
 *  type=SWAP:    decreases a beamlet A and increases a beamlet B of the same station (neighborhood "swap"):
 *                A relieves the organs, B compensates the cold tumor voxels. level = index of the pair.
 */
struct NeighborMove {
  enum Type {BEAMLET=1, LEVEL=2, SWAP=3};
  int type;
  int station_id;
  int level;
  int action;      // +1: increase, -1: decrease
  int beamlet_id;
};

enum NeighborhoodType {
  intensity = 1, // LEVEL moves
  aperture = 2,  // BEAMLET moves
  mixed = 3,     // both (used by the perturbation)
  swap = 4       // SWAP moves (only with --targeted and an admissible plan)
};

/* Iterated local search over the intensity matrices of the stations.
 *
 * The search is guided by the search function (SF) and the best solutions are
 * recorded according to the objective function (OF); both are evaluators sharing
 * the same fluence map.
 */
class ILS {
public:
  // sf: search function (if NULL, evaluators[sf_eval])
  ILS(vector<Evaluator*>& evaluators, int sf_eval=0, int of_eval=0, Evaluator* sf=NULL);
  ~ILS();

  /* Iterated local search: first-improvement local search + perturbation of the best plan.
   *  max_evaluations:   budget of evaluations (0: a single local search)
   *  ls_neighborhoods:  neighborhoods explored in order by the local search
   *  pr_neigh:          proportion of each neighborhood explored before switching to the next one
   *  perturbation_size: number of random moves of the perturbation (0: a single local search)
   *  min_delta_eval:    minimum improvement for accepting a move
   *  switch_patience:   number of accepted moves without improving OF before
   *                     switching the search function to OF (0: never)
   *  output_stream:     a line with the evaluations is written after each accepted move
   * Returns the best SF evaluation. The best OF value and plan are kept in best_evals and best_plan_of.
   */
  double iteratedLocalSearch (Plan& current_plan, int max_evaluations,
                              vector<NeighborhoodType>& ls_neighborhoods, vector<double>& pr_neigh,
                              int perturbation_size, double min_delta_eval, int switch_patience,
                              ofstream& output_stream, int& used_evaluations, std::clock_t time_begin,
                              bool verbose);

  /* Targeted neighborhoods: the moves predicted to improve the global score gs
   * (first-order approximation) are explored first, sorted by predicted improvement. */
  // (only once the plan is admissible: far from admissibility the prediction is poor)
  void set_targeted(EvaluatorGS* gs);
  // targeted neighborhoods for the quadratic penalty F (Zmin, Zmax, w of the evaluator)
  void set_targeted_F(Evaluator* f, int every=20){ target_f=f; grad_every=every; }

  // if a local search ends in a non admissible plan, continue with the objective function (needs --targeted)
  bool rescue=false;
  // while the plan is not admissible, explore first the level moves (needs --targeted)
  bool climb_levels=false;
  double climb_after=0.0; // ... only after this fraction of the budget
  bool ever_admissible=false; // an admissible plan was already reached (the climb is no longer needed)
  long rescues=0;
  std::ofstream* trace=nullptr;
  string perturbation_type="mixed"; // mixed (random moves), merge (merge adjacent levels), flatten (one level per station)
  void merge_levels(Station& s, int a, int b); // optional: one line per ILS iteration (--ils-trace)

  // best value found for each evaluator
  vector<double> best_evals;
  // plan with the best OF value
  Plan* best_plan_of=NULL;

private:
  vector<Evaluator*> evaluators;
  Evaluator* SF_evaluator; // search function
  Evaluator* OF_evaluator; // objective function
  int of_eval;
  Plan* best_planOF_ls=NULL; // best OF plan of the current local search (for switching)

  double FILocalSearch (Plan& current_plan, int max_evaluations,
                        vector<NeighborhoodType>& ls_neighborhoods, vector<double>& pr_neigh,
                        double min_delta_eval, int switch_patience,
                        ofstream& output_stream, int& used_evaluations, std::clock_t time_begin, bool verbose);

  void perturbation(Plan& current_plan, int perturbation_size, bool verbose);

  // shuffled list of moves of the neighborhood
  vector <NeighborMove> getNeighborhood(Plan& current_plan, NeighborhoodType ls_neighborhood);
  vector <NeighborMove> getShuffledLevelMoves(Plan &P);
  vector <NeighborMove> getShuffledBeamletMoves(Plan &P);

  // changes (beamlet, delta intensity) in the station produced by the move (empty: invalid move)
  list<pair<int, double> > get_changes_in_fm(Plan &current_plan, NeighborMove move);
  void applyMove (Plan & current_plan, NeighborMove move);

  void record_evaluations(Plan& current_plan);

  static int myrandom (int i) { return std::rand()%i;}

  // targeting
  EvaluatorGS* target_gs=NULL;
  // targeting with the quadratic penalty F (exact gradient, recomputed every grad_every accepted moves)
  Evaluator* target_f=NULL;
  int grad_every=20;
  long accepted_moves=0, grad_moves=-1;
  void compute_gradient_F(Plan& P);
  // rows[angle][o][k] = (b, dose) for the voxels of the organs with percentile criteria
  map<int, vector< vector< vector< pair<int,double> > > > > rows;
  // colsum[angle][b] = sum over the organs with Dmean criteria of w/(max*n) * dose of the beamlet in the organ
  map<int, vector<double> > colsum;
  // grad[station][b]: approximate derivative of gs w.r.t. the intensity of the beamlet
  vector< vector<double> > grad;
  // diagonal second derivative (F targeting)
  vector< vector<double> > hess;
  // part of grad due to the cold tumor voxels
  vector< vector<double> > grad_cold;
  bool target_admissible();
  void compute_gradient(Plan& P);
  void sort_by_prediction(Plan& P, vector<NeighborMove>& moves);

  // swap moves: (beamlet A decreased, beamlet B increased) of each move
  vector< pair<int,int> > swap_pairs;
  struct SwapInfo { int angle; int st; double dA, dB; };   // station angle/index and intensity steps of each pair
  vector<SwapInfo> swap_info;
  struct TumorCrit { int o; int idx; double min; int below; };
  vector<TumorCrit> swap_tumor;                   // tumor criteria and voxels below the minimum now
  bool swap_admissible(int pair_id);
  int swap_candidates=6;
  vector<NeighborMove> getSwapMoves(Plan& P);
  static list<pair<int,double> > apply_swap(Station& s, pair<int,int> ab);
public:
  void set_swap_candidates(int n){ swap_candidates=n; }
private:
};

}

#endif /* ILS_H_ */
