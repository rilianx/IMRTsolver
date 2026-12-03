/*
 * ILS.cpp
 *
 *  Created on: 1 ago. 2018
 *      Author: leslie
 */

#include <algorithm>
#include <iostream>

#include "ILS.h"
#include "EvaluatorGScore.h"

namespace imrt {

ILS::ILS(vector<Evaluator*>& evaluators, int sf_eval, int of_eval, Evaluator* sf) :
  best_evals(evaluators.size(), numeric_limits<double>::infinity()),
  evaluators(evaluators), of_eval(of_eval) {
  SF_evaluator=(sf)? sf : evaluators[sf_eval];
  OF_evaluator=evaluators[of_eval];
}

ILS::~ILS(){
  delete best_plan_of;
  delete best_planOF_ls;
}

double ILS::iteratedLocalSearch (Plan& current_plan, int max_evaluations,
                                 vector<NeighborhoodType>& ls_neighborhoods, vector<double>& pr_neigh,
                                 int perturbation_size, double min_delta_eval, int switch_patience,
                                 ofstream& output_stream, int& used_evaluations, std::clock_t time_begin,
                                 bool verbose) {
  double best_eval = SF_evaluator->get_evaluation();
  Plan best_plan(current_plan);
  int iter = 0;
  if (trace && trace->is_open()) *trace << "iter;evals;time;ls_eval;best_before;ls_OF;improved" << endl;

  while (true) {
    double eval = FILocalSearch(current_plan, max_evaluations, ls_neighborhoods, pr_neigh,
                                min_delta_eval, switch_patience, output_stream, used_evaluations,
                                time_begin, verbose);

    // rescue: the local search got stuck in a non admissible plan -> continue with the objective
    // function (which only pushes the tumor coverage while the plan is not admissible)
    if (rescue && target_gs && SF_evaluator != OF_evaluator && !target_admissible()
        && !(max_evaluations!=0 && used_evaluations>=max_evaluations)) {
      Evaluator* sf = SF_evaluator;
      SF_evaluator = OF_evaluator;
      FILocalSearch(current_plan, max_evaluations, ls_neighborhoods, pr_neigh,
                    min_delta_eval, switch_patience, output_stream, used_evaluations,
                    time_begin, verbose);
      SF_evaluator = sf;
      eval = SF_evaluator->eval(current_plan);
      rescues++;
    }

    if (trace && trace->is_open())
      *trace << iter << ";" << used_evaluations << ";" << double(clock() - time_begin) / CLOCKS_PER_SEC << ";"
             << eval << ";" << best_eval << ";" << OF_evaluator->get_evaluation() << ";" << (eval < best_eval) << endl;
    iter++;
    if (eval < best_eval) {
      best_eval = eval;
      best_plan = current_plan;
    }
    current_plan = best_plan;

    if (max_evaluations!=0 && used_evaluations>=max_evaluations) break;
    if (perturbation_size == 0) break;

    perturbation(current_plan, perturbation_size, verbose);
  }
  return best_eval;
}

double ILS::FILocalSearch (Plan& current_plan, int max_evaluations,
                           vector<NeighborhoodType>& ls_neighborhoods, vector<double>& pr_neigh,
                           double min_delta_eval, int switch_patience,
                           ofstream& output_stream, int& used_evaluations, std::clock_t time_begin,
                           bool verbose) {
  double current_eval = SF_evaluator->eval(current_plan);
  grad_moves = -1; // the plan changed (perturbation): recompute the gradient
  double best_OF = OF_evaluator->incremental_eval();
  int OF_no_improv=0;

  int id_neigh=0;
  int last_improved_neigh=0;
  bool level_tried=false; // climb: the level neighborhood was already explored without improvement
  while (true) {
    NeighborhoodType current_neighborhood = ls_neighborhoods[id_neigh];
    double pr = pr_neigh[id_neigh];
    // climb: while the plan is not admissible, the level moves are explored first
    // (only until the first admissible plan: afterwards the perturbed plans may be briefly non admissible)
    if (climb_levels && target_gs && !ever_admissible && target_admissible()) ever_admissible = true;
    bool climbing = climb_levels && target_gs && !ever_admissible && !level_tried
                    && used_evaluations >= climb_after*max_evaluations;
    if (climbing) { current_neighborhood = intensity; pr = 1.0; }
    vector <NeighborMove> neighborhood = getNeighborhood(current_plan, current_neighborhood);

    //the first move improving eval more than min_delta_eval is selected
    bool improvement = false;
    list<pair<int, double>> changes;
    NeighborMove move;
    for(int n = 0; n<(double)neighborhood.size()*pr; n++){
      move = neighborhood[n];
      if(move.type==NeighborMove::SWAP && !swap_admissible(move.level)) continue;
      changes = get_changes_in_fm(current_plan,move);
      if(changes.empty()) continue;

      double delta_eval = SF_evaluator->get_delta_eval (changes, current_plan.get_station(move.station_id)->getAngle());
      used_evaluations++;

      if( -delta_eval >= min_delta_eval ) {
        improvement = true;
        accepted_moves++;
        break;
      }
      if (max_evaluations!=0 && used_evaluations>=max_evaluations) break;
    }

    if (climbing) {
      // climbing step: on improvement apply it (below), otherwise continue with the usual neighborhoods
      if (!improvement) {
        level_tried = true;
        if (max_evaluations!=0 && used_evaluations>=max_evaluations) break;
        continue;
      }
    }
    if (improvement) level_tried = false;

    if (improvement) {
      applyMove(current_plan, move);
      current_eval = SF_evaluator->incremental_eval (changes,  current_plan.get_station(move.station_id)->getAngle());
      last_improved_neigh = id_neigh;

      //update evaluation of other evaluators
      for(int i=0; i<evaluators.size(); i++)
        if (evaluators[i]!=SF_evaluator) evaluators[i]->incremental_eval();

      if(SF_evaluator!=OF_evaluator){
        double OF = OF_evaluator->get_evaluation();
        if(best_OF == 0.0 || OF < best_OF) {
          OF_no_improv=0;
          best_OF=OF;
          if(best_planOF_ls) *best_planOF_ls=current_plan;
          else best_planOF_ls=new Plan(current_plan);
        }else OF_no_improv++;

        //switch the search function to OF, starting from the best OF plan
        if (switch_patience>0 && OF_no_improv>=switch_patience){
          if(verbose) cout << "switch evaluator" << endl;
          SF_evaluator=OF_evaluator;
          if(best_planOF_ls){
            current_plan=*best_planOF_ls;
            SF_evaluator->eval(current_plan);
          }
          current_eval = SF_evaluator->get_evaluation();
        }
      }

      record_evaluations(current_plan);

      if(verbose){
        cout << "Scores: " << used_evaluations << " " ;
        if(dynamic_cast<EvaluatorGS*>(OF_evaluator))
          for (auto& score : dynamic_cast<EvaluatorGS*>(OF_evaluator)->scores )
            cout << score.value << " ";
        for(auto ev:evaluators) cout << ev->get_evaluation() << ";";
        cout << current_neighborhood << ";" << endl;
      }

      if (output_stream.is_open()) {
        double used_time = double(clock() - time_begin) / CLOCKS_PER_SEC;
        output_stream <<  used_evaluations <<";";
        output_stream <<  used_time <<";";
        if(dynamic_cast<EvaluatorGS*>(OF_evaluator))
          for (auto& score : dynamic_cast<EvaluatorGS*>(OF_evaluator)->scores )
            output_stream << score.value << ";";
        for(auto ev:evaluators)
          output_stream << ev->get_evaluation() << ";";
        output_stream << current_neighborhood << ";";
        output_stream << min_delta_eval <<";";
        output_stream << (SF_evaluator==OF_evaluator) << endl;
      }
    }

    if (max_evaluations!=0 && used_evaluations>=max_evaluations) break;

    //change neighbourhood
    if(!improvement) id_neigh = (id_neigh+1) % ls_neighborhoods.size();

    // cycled over all the neighbourhoods without improvement
    if (!improvement && id_neigh == last_improved_neigh) break;
  }

  return(current_eval);
}

// Keep the best value of each evaluator, and the plan with the best OF value
void ILS::record_evaluations(Plan& current_plan){
  for(int i=0; i<evaluators.size(); i++){
    double ev=evaluators[i]->get_evaluation();
    if(ev<best_evals[i]){
      best_evals[i]=ev;
      if(i==of_eval){
        if(best_plan_of) *best_plan_of=current_plan;
        else best_plan_of=new Plan(current_plan);
      }
    }
  }
}

/* merge the intensity levels a < b of a station: both take their mean intensity (weighted by the number of beamlets);
 * the nested apertures stay nested (unimodal rows) and a level is freed for the local search */
void ILS::merge_levels(Station& s, int a, int b){
  int na = s.int2nb.count(a)? s.int2nb[a] : 0, nb = s.int2nb.count(b)? s.int2nb[b] : 0;
  if(na + nb == 0) return;
  int t = (int) std::lround((double) (a*na + b*nb) / (na + nb));
  if(a == 0) t = (t == 0)? 0 : b;            // the closed beamlets stay closed
  for (int i=0; i<s.I.nb_rows(); i++)
    for (int j=0; j<s.I.nb_cols(); j++)
      if(s.I(i,j) == a || s.I(i,j) == b) s.change_intensity(i, j, t);
}

void ILS::perturbation(Plan& current_plan, int perturbation_size, bool verbose) {
  if(verbose) cout << "perturbation (" << perturbation_type << ")" << endl;
  if(perturbation_type == "merge" || perturbation_type == "flatten"){
    int nst = current_plan.get_stations().size();
    for (int k=0; k<perturbation_size; k++) {
      Station* s = current_plan.get_station(rand() % nst);
      vector<int> lv;
      for(auto& p : s->int2nb) if(p.first > 0 && p.second > 0) lv.push_back(p.first);
      if(perturbation_type == "flatten"){
        while(lv.size() >= 2){ merge_levels(*s, lv[0], lv[1]); lv.clear();
          for(auto& p : s->int2nb) if(p.first > 0 && p.second > 0) lv.push_back(p.first); }
      } else if(lv.size() >= 2){
        int i = rand() % (lv.size()-1);
        merge_levels(*s, lv[i], lv[i+1]);
      }
    }
    return;
  }
  for (int i=0; i < perturbation_size; i++) {
    vector <NeighborMove> neighborhood = getNeighborhood(current_plan, NeighborhoodType::mixed);
    NeighborMove move = neighborhood[i];
    list<pair<int, double> > changes = get_changes_in_fm(current_plan, move);
    if(changes.empty()){i--; continue;}
    applyMove(current_plan, move);
    if(verbose)
      cout << " -move type " << move.type << ", s:" << move.station_id << ", l:" << move.level <<
              ", b:" << move.beamlet_id << ", action:"<< move.action << endl;
  }
}

vector < NeighborMove > ILS::getShuffledLevelMoves(Plan &P){
  vector< NeighborMove > moves;
  int k=0;
  for(auto s:P.get_stations()){
    moves.push_back({NeighborMove::LEVEL,k,0,+1,0});
    for(int i=0; i<s->getNbApertures(); i++){
      moves.push_back({NeighborMove::LEVEL,k,i+1,+1,0});
      moves.push_back({NeighborMove::LEVEL,k,i+1,-1,0});
    }
    k++;
  }
  std::random_shuffle ( moves.begin(), moves.end(), myrandom);
  return(moves);
}

vector < NeighborMove > ILS::getShuffledBeamletMoves(Plan &P){
  vector < NeighborMove > moves;
  int k=0;
  for(auto s:P.get_stations()){
    for (int i=0; i<s->I.nb_rows();i++)
      for (int j=0; j<s->I.nb_cols(); j++)
        if(s->I(i,j)!=-1){
          if(s->next_intensity(i,j) != s->I(i,j))
            moves.push_back({NeighborMove::BEAMLET,k,0,+1,s->pos2beam.at(make_pair(i,j))});
          if(s->prev_intensity(i,j) != s->I(i,j))
            moves.push_back({NeighborMove::BEAMLET,k,0,-1,s->pos2beam.at(make_pair(i,j))});
        }
    k++;
  }
  std::random_shuffle ( moves.begin(), moves.end(), myrandom);
  return moves;
}

vector < NeighborMove> ILS::getNeighborhood(Plan& current_plan, NeighborhoodType ls_neighborhood){
  if (ls_neighborhood == swap) return getSwapMoves(current_plan);
  if (ls_neighborhood == intensity || ls_neighborhood == aperture){
    vector<NeighborMove> moves = (ls_neighborhood == intensity)?
      getShuffledLevelMoves(current_plan) : getShuffledBeamletMoves(current_plan);
    if (target_gs || target_f) sort_by_prediction(current_plan, moves);
    return moves;
  }

  //mixed
  vector< NeighborMove > final_list = getShuffledLevelMoves(current_plan);
  vector< NeighborMove > a_list = getShuffledBeamletMoves(current_plan);
  final_list.insert(final_list.end(), a_list.begin(), a_list.end());
  std::random_shuffle(final_list.begin(), final_list.end());
  return(final_list);
}

list<pair<int, double> > ILS::get_changes_in_fm(Plan &current_plan, NeighborMove move){
  Station* s = current_plan.get_station(move.station_id);
  list<pair<int, double> > changes;

  if (move.type == NeighborMove::SWAP) {
    Station copy(*s);
    return apply_swap(copy, swap_pairs[move.level]);
  }

  if (move.type == NeighborMove::BEAMLET) {
    pair<int,int> pos = s->getPos(move.beamlet_id);
    int i = pos.first, j = pos.second;
    double intensity = (move.action < 0)? s->prev_intensity(i,j) : s->next_intensity(i,j);
    if(intensity == s->I(i,j)) return changes; //the move is not valid
    changes.push_back(make_pair(move.beamlet_id, intensity-s->I(i,j)));
  } else {
    double intens = move.level;
    if((int)intens > s->int2nb.size() || (intens == 0.0 && s->int2nb.size()==s->getNbApertures()) )
      return changes;
    if(intens != 0.0){
      auto iter=s->int2nb.begin();
      std::advance( iter, ((int) intens-1) );
      intens = iter->first;
    }
    changes = s->get_changes_intensity_move(intens, (move.action < 0)? -1.0 : +1.0);
  }
  return changes;
}

void ILS::applyMove (Plan & current_plan, NeighborMove move) {
  Station* s = current_plan.get_station(move.station_id);

  if (move.type == NeighborMove::SWAP) {
    apply_swap(*s, swap_pairs[move.level]);
    return;
  }

  if (move.type == NeighborMove::BEAMLET) {
    pair<int,int> pos = s->getPos(move.beamlet_id);
    int i = pos.first, j = pos.second;
    double intensity = (move.action < 0)? s->prev_intensity(i,j) : s->next_intensity(i,j);
    s->change_intensity(i, j, intensity);
  } else {
    double intens = move.level;
    if(intens != 0.0){
      auto iter=s->int2nb.begin();
      std::advance( iter, ((int) intens-1) );
      intens = iter->first;
    }
    s->change_intensity(intens, (move.action < 0)? -1.0 : +1.0);
  }
}


void ILS::set_targeted(EvaluatorGS* gs){
  target_gs = gs;
  const FluenceMap& fm = gs->fm_structure;
  int nb_organs = fm.getNbOrgans();
  vector<bool> percentile(nb_organs,false);
  vector<double> u(nb_organs,0.0); // uniform weight per voxel (Dmean criteria)
  for(const Score& sc : gs->scores){
    if(sc.t==Score::Dmean && sc.max_value>0) u[sc.organ] += sc.weight/(sc.max_value*fm.getFM()[sc.organ].size());
    else percentile[sc.organ]=true;
  }
  for(int a : fm.getAngles()){
    auto& r = rows[a]; r.resize(nb_organs);
    vector<double>& cs = colsum[a];
    for(int o=0; o<nb_organs; o++){
      const SparseDeposition* dep = fm.getDeposition(a,o);
      if(!dep) continue;
      if(cs.empty()) cs.assign(dep->size(), 0.0);
      if(percentile[o]) r[o].resize(fm.getFM()[o].size());
      for(int b=0; b<dep->size(); b++)
        for(auto& kd : (*dep)[b]){
          if(u[o]!=0.0) cs[b] += u[o]*kd.second;
          if(percentile[o]) r[o][kd.first].push_back(make_pair(b, kd.second));
        }
    }
  }
}

// gradient of the global score w.r.t. the intensity of each beamlet of each station
// the tumor criteria (D x >= min) of the target evaluator hold in the current fluence map
bool ILS::target_admissible(){
  const vector< vector<double> >& FM = target_gs->fm_structure.getFM();
  for(const Score& sc : target_gs->scores){
    if(sc.t!=Score::D || sc.min_value<=0) continue;
    vector<double> d = FM[sc.organ];
    int idx = (d.size()-1)*(1.0-sc.x/100.0);
    nth_element(d.begin(), d.begin()+idx, d.end());
    if(d[idx] < sc.min_value) return false;
  }
  return true;
}

void ILS::compute_gradient(Plan& P){
  const vector< vector<double> >& FM = target_gs->fm_structure.getFM();
  // weights of the voxels in the cold (tumor) and hot sets
  vector< vector< pair<int,double> > > vw(FM.size());
  for(const Score& sc : target_gs->scores){
    if(sc.t==Score::Dmean) continue;
    int o=sc.organ; int n=FM[o].size();
    vector<pair<double,int> > dk(n);
    for(int k=0;k<n;k++) dk[k]=make_pair(FM[o][k],k);
    if(sc.min_value>0){ // tumor: coldest (100-x)% voxels
      int idx = (n-1)*(1.0-sc.x/100.0);
      nth_element(dk.begin(), dk.begin()+idx, dk.end());
      double v = max(dk[idx].first, 1e-6);
      double wv = -sc.weight*sc.min_value/(v*v)/(idx+1);
      for(int i=0;i<=idx;i++) vw[o].push_back(make_pair(dk[i].second, wv));
    }else{ // upper bound on a percentile: hottest voxels (at least 1%)
      int m = max(1, (int) (n*max(sc.x, 1.0)/100.0));
      nth_element(dk.begin(), dk.begin()+(n-m), dk.end());
      double wv = sc.weight/sc.max_value/m;
      for(int i=n-m;i<n;i++) vw[o].push_back(make_pair(dk[i].second, wv));
    }
  }
  grad.resize(P.getNStations());
  grad_cold.resize(P.getNStations());
  int k=0;
  for(Station* s : P.get_stations()){
    int a = s->getAngle();
    grad[k] = colsum.at(a);
    grad_cold[k].assign(grad[k].size(), 0.0);
    auto& r = rows.at(a);
    for(int o=0;o<vw.size();o++)
      for(auto& kw : vw[o])
        for(auto& bd : r[o][kw.first]){
          grad[k][bd.first] += kw.second*bd.second;
          if(kw.second < 0) grad_cold[k][bd.first] += kw.second*bd.second;
        }
    k++;
  }
}

// moves predicted to improve first (sorted by predicted improvement), then the others (shuffled)
void ILS::sort_by_prediction(Plan& P, vector<NeighborMove>& moves){
  if(target_f){
    if(grad_moves<0 || accepted_moves-grad_moves >= grad_every){ compute_gradient_F(P); grad_moves=accepted_moves; }
  }else{
    // far from admissibility the linear prediction is poor: keep the random order
    if(!target_admissible()) return;
    compute_gradient(P);
  }
  vector< pair<double,int> > pred(moves.size());
  for(int i=0;i<moves.size();i++){
    NeighborMove& m = moves[i];
    double p=0.0;
    if(m.type==NeighborMove::BEAMLET && !target_f) p = m.action*grad[m.station_id][m.beamlet_id];
    else{
      // F: second-order prediction with the actual intensity changes
      list<pair<int,double> > ch = get_changes_in_fm(P, m);
      for(auto& bd : ch){
        p += bd.second*grad[m.station_id][bd.first];
        if(target_f) p += 0.5*bd.second*bd.second*hess[m.station_id][bd.first];
      }
      if(ch.empty()) p = numeric_limits<double>::infinity();
    }
    pred[i]=make_pair(p,i);
  }
  // GS: predicted improvements sorted; F: only partitioned (keeping the random order works better)
  bool sorted_pred = (target_f==NULL);
  stable_sort(pred.begin(), pred.end(), [sorted_pred](const pair<double,int>& a, const pair<double,int>& b){
    bool na=a.first<0, nb=b.first<0;
    if(na!=nb) return na;
    return sorted_pred && na && a.first<b.first;
  });
  vector<NeighborMove> sorted(moves.size());
  for(int i=0;i<moves.size();i++) sorted[i]=moves[pred[i].second];
  moves.swap(sorted);
}


// decrease beamlet A, increase beamlet B (each one to its previous/next available intensity)
list<pair<int,double> > ILS::apply_swap(Station& s, pair<int,int> ab){
  list<pair<int,double> > diff;
  pair<int,int> pa = s.getPos(ab.first);
  s.change_intensity(pa.first, pa.second, s.prev_intensity(pa.first,pa.second), &diff);
  pair<int,int> pb = s.getPos(ab.second);
  s.change_intensity(pb.first, pb.second, s.next_intensity(pb.first,pb.second), &diff);
  return diff;
}

/* Swap moves (the plan must be admissible). With the gradient split in an organ part g (organs and hot
 * tumor voxels) and a cold part c (cold tumor voxels, <= 0):
 *  A candidates (decrease): valid decrease, g > 0, best g/|c| (organ relief per cold loss)
 *  B candidates (increase): valid increase, c < 0, best |c|/g (cold gain per organ cost)
 * A pair is kept if the predicted organ change is < 0; pairs are sorted by predicted organ change.
 * The exact admissibility of a pair is checked (swap_admissible) only when it is about to be evaluated. */
vector<NeighborMove> ILS::getSwapMoves(Plan& P){
  vector<NeighborMove> moves;
  swap_pairs.clear();
  if(!target_gs || !target_admissible()) return moves;
  compute_gradient(P);

  // tumor criteria for the exact admissibility check of the swaps (swap_admissible)
  const vector< vector<double> >& FM = target_gs->fm_structure.getFM();
  swap_tumor.clear();
  for(const Score& sc : target_gs->scores){
    if(sc.t!=Score::D || sc.min_value<=0) continue;
    int n = FM[sc.organ].size(), below=0;
    for(double d : FM[sc.organ]) if(d < sc.min_value) below++;
    swap_tumor.push_back({sc.organ, (int) ((n-1)*(1.0-sc.x/100.0)), sc.min_value, below});
  }
  swap_info.clear();

  vector< pair<double,int> > pred;
  int st=0;
  for(Station* s : P.get_stations()){
    // (ratio, beamlet, intensity step, g, c)
    vector< tuple<double,int,double,double,double> > A, B;
    for(auto& bp : s->beam2pos){
      int b = bp.first, i = bp.second.first, j = bp.second.second;
      double c = grad_cold[st][b], g = grad[st][b] - c;
      double dn = s->I(i,j) - s->prev_intensity(i,j);
      double up = s->next_intensity(i,j) - s->I(i,j);
      if(dn > 0 && g > 0) A.push_back(make_tuple(-g/(1e-12-c), b, dn, g, c));
      if(up > 0 && c < 0) B.push_back(make_tuple(c/max(g,1e-12), b, up, g, c));
    }
    int na = min((int)A.size(), swap_candidates), nb = min((int)B.size(), swap_candidates);
    partial_sort(A.begin(), A.begin()+na, A.end());
    partial_sort(B.begin(), B.begin()+nb, B.end());

    for(int ia=0; ia<na; ia++)
      for(int ib=0; ib<nb; ib++){
        int a = get<1>(A[ia]), b = get<1>(B[ib]);
        if(a==b) continue;
        double dorg  = -get<2>(A[ia])*get<3>(A[ia]) + get<2>(B[ib])*get<3>(B[ib]);
        if(dorg >= 0) continue;
        swap_info.push_back(SwapInfo{s->getAngle(), st, get<2>(A[ia]), get<2>(B[ib])});
        swap_pairs.push_back(make_pair(a,b));
        pred.push_back(make_pair(dorg, moves.size()));
        moves.push_back({NeighborMove::SWAP, st, (int) swap_pairs.size()-1, 0, 0});
      }
    st++;
  }
  sort(pred.begin(), pred.end());
  vector<NeighborMove> sorted;
  for(auto& pi : pred) sorted.push_back(moves[pi.second]);
  return sorted;
}


/* Exact gradient of the quadratic penalty F w.r.t. the intensity of each beamlet:
 *   dF/dd_k = 2 w_o/n_o (d_k - Zmax_o) if d_k > Zmax_o,  -2 w_o/n_o (Zmin_o - d_k) if d_k < Zmin_o */
void ILS::compute_gradient_F(Plan& P){
  const FluenceMap& fm = target_f->fm_structure;
  const vector< vector<double> >& FM = fm.getFM();
  vector< vector<double> > deriv(FM.size());
  for(int o=0;o<FM.size();o++){
    int n=FM[o].size(); deriv[o].assign(n, 0.0);
    double w=target_f->w[o], zmin=target_f->Zmin[o], zmax=target_f->Zmax[o];
    for(int k=0;k<n;k++){
      double d=FM[o][k];
      if(d > zmax) deriv[o][k] = 2*w*(d-zmax)/n;
      else if(d < zmin) deriv[o][k] = -2*w*(zmin-d)/n;
    }
  }
  // diagonal of the hessian: 2 w_o/n_o dep^2 over the penalized voxels (approximation: the voxels
  // penalized now, or reachable for the tumor, whose interval Zmin=Zmax is degenerate)
  vector< vector<double> > curv(FM.size());
  for(int o=0;o<FM.size();o++){
    int n=FM[o].size(); curv[o].assign(n, 0.0);
    double w=target_f->w[o], zmin=target_f->Zmin[o], zmax=target_f->Zmax[o];
    for(int k=0;k<n;k++)
      if(FM[o][k] > zmax || FM[o][k] < zmin || zmin >= zmax) curv[o][k] = 2*w/n;
  }
  grad.resize(P.getNStations());
  hess.resize(P.getNStations());
  int st=0;
  for(Station* s : P.get_stations()){
    int a = s->getAngle();
    grad[st].assign(s->beam2pos.size(), 0.0);
    hess[st].assign(s->beam2pos.size(), 0.0);
    for(int o=0;o<FM.size();o++){
      const SparseDeposition* dep = fm.getDeposition(a,o);
      if(!dep) continue;
      for(int b=0;b<dep->size() && b<grad[st].size();b++){
        double g=0.0, h=0.0;
        for(auto& kd : (*dep)[b]){ g += kd.second*deriv[o][kd.first]; h += kd.second*kd.second*curv[o][kd.first]; }
        grad[st][b] += g; hess[st][b] += h;
      }
    }
    st++;
  }
}


/* Exact admissibility check of a swap move: the dose is linear in the intensities, so the number of tumor
 * voxels below the minimum after the swap is computed from the columns of A and B. */
bool ILS::swap_admissible(int pair_id){
  const FluenceMap& fm = target_gs->fm_structure;
  const vector< vector<double> >& FM = fm.getFM();
  const SwapInfo& si = swap_info[pair_id];
  int a = swap_pairs[pair_id].first, b = swap_pairs[pair_id].second;
  for(auto& t : swap_tumor){
    const SparseDeposition* dep = fm.getDeposition(si.angle, t.o);
    if(!dep) continue;
    const vector< pair<int,double> >& ca = (*dep)[a];
    const vector< pair<int,double> >& cb = (*dep)[b];
    const vector<double>& f = FM[t.o];
    int below = t.below; size_t i=0, j=0;
    while(i<ca.size() || j<cb.size()){
      int k; double delta=0.0;
      if(j>=cb.size() || (i<ca.size() && ca[i].first < cb[j].first)) { k=ca[i].first; delta=-si.dA*ca[i].second; i++; }
      else if(i>=ca.size() || cb[j].first < ca[i].first) { k=cb[j].first; delta=si.dB*cb[j].second; j++; }
      else { k=ca[i].first; delta=-si.dA*ca[i].second+si.dB*cb[j].second; i++; j++; }
      below += (f[k]+delta < t.min) - (f[k] < t.min);
    }
    if(below > t.idx) return false;
  }
  return true;
}

}
