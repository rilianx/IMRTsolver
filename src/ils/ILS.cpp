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

ILS::ILS(vector<Evaluator*>& evaluators, int sf_eval, int of_eval) :
  best_evals(evaluators.size(), numeric_limits<double>::infinity()),
  evaluators(evaluators), of_eval(of_eval) {
  SF_evaluator=evaluators[sf_eval];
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

  while (true) {
    double eval = FILocalSearch(current_plan, max_evaluations, ls_neighborhoods, pr_neigh,
                                min_delta_eval, switch_patience, output_stream, used_evaluations,
                                time_begin, verbose);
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
  double best_OF = OF_evaluator->incremental_eval();
  int OF_no_improv=0;

  int id_neigh=0;
  int last_improved_neigh=0;
  while (true) {
    NeighborhoodType current_neighborhood = ls_neighborhoods[id_neigh];
    vector <NeighborMove> neighborhood = getNeighborhood(current_plan, current_neighborhood);

    //the first move improving eval more than min_delta_eval is selected
    bool improvement = false;
    list<pair<int, double>> changes;
    NeighborMove move;
    for(int n = 0; n<(double)neighborhood.size()*pr_neigh[id_neigh]; n++){
      move = neighborhood[n];
      changes = get_changes_in_fm(current_plan,move);
      if(changes.empty()) continue;

      double delta_eval = SF_evaluator->get_delta_eval (changes, current_plan.get_station(move.station_id)->getAngle());
      used_evaluations++;

      if( -delta_eval >= min_delta_eval ) {
        improvement = true;
        break;
      }
      if (max_evaluations!=0 && used_evaluations>=max_evaluations) break;
    }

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

void ILS::perturbation(Plan& current_plan, int perturbation_size, bool verbose) {
  if(verbose) cout << "perturbation" << endl;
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
  if (ls_neighborhood == intensity) return getShuffledLevelMoves(current_plan);
  if (ls_neighborhood == aperture) return getShuffledBeamletMoves(current_plan);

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

}
