/*
 * light_solver.cpp
 *
 * Iterated local search for the intensity-based IMRT problem guided by
 * global-score (GS) evaluators.
 */

#include <iostream>
#include <fstream>
#include <sstream>
#include <map>
#include <ctime>
#include <unistd.h>
#include <sys/stat.h>

#include "Evaluator.h"
#include "EvaluatorF.h"
#include "EvaluatorGScore.h"
#include "EvaluatorSum.h"
#include "Plan.h"
#include "ILS.h"
#include "args.hxx"

using namespace std;
using namespace imrt;

static vector<string> split(const string& s, char delimiter){
  vector<string> tokens;
  string token;
  istringstream tokenStream(s);
  while (getline(tokenStream, token, delimiter))
    tokens.push_back(token);
  return tokens;
}

static vector<double> split_doubles(const string& s){
  vector<double> v;
  for(auto& t : split(s, ',')) v.push_back(stod(t));
  return v;
}

/* Score file: the evaluator type (gs|gs2|gs_ils|gs_sqr|gs_relu|gs_oar) followed by
 * one criterion per line: type(D|Dmean|Dlow|Dhigh) x organ min max weight. Lines starting with # are comments. */
static EvaluatorGS* load_evaluator(FluenceMap& fm, const string& file){
  ifstream indata(file);
  if(!indata) throw runtime_error("unable to open score file: " + file);
  cout << "reading:" << file << endl;

  string function; indata >> function;
  EvaluatorGS::Type t;
  if( function == "gs_relu" || function == "gs_oar") t=EvaluatorGS::GS_RELU;
  else if( function == "gs") t=EvaluatorGS::GS;
  else if( function == "gs2" || function == "gs_ils" ) t=EvaluatorGS::GS2;
  else if( function == "gs_sqr" ) t=EvaluatorGS::GS_SQUARED;
  else throw invalid_argument("unknown evaluator type in " + file + ": " + function);

  list<Score> scores;
  string type;
  while ( indata >> type ) {
    if (type[0]=='#'){
      string aux;
      getline(indata,aux);
      continue;
    }
    double x, min_value, max_value, weight;
    int organ;
    indata >>  x >> organ >> min_value >> max_value >> weight;
    bool hard = (type[0]=='!');
    if (hard) type = type.substr(1);
    bool after = (type[0]=='@');
    if (after) type = type.substr(1);
    Score::Type st;
    if (type=="D") st = Score::D;
    else if (type=="Dmean") st= Score::Dmean;
    else if (type=="Dlow") st= Score::Dlow;
    else if (type=="Dhigh") st= Score::Dhigh;
    else throw invalid_argument("unknown score type in " + file + ": " + type);
    if (hard && max_value<=0) throw invalid_argument("a hard criterion needs a maximum value: " + file);
    scores.push_back(Score(st,x,organ,min_value,max_value,weight));
    scores.back().hard = hard;
    scores.back().after_admissible = after;
  }
  return new EvaluatorGS(fm, vector<double>(), vector<double>(), vector<double>(), scores, t);
}

/* Organ name of a deposition file: the first word after the numbers (angles) of the name
 *   e.g. data/TRT00X/TRT004_0-70-140-210-280-DDM_VEJIGA.dat -> DDM */
static string get_organ_name(string str){
  for(char c : string("_-/")) std::replace(str.begin(), str.end(), c, ' ');
  stringstream ss(str);
  string temp, organ_name;
  bool flag=false;
  while (ss >> temp) {
    int found;
    if (stringstream(temp) >> found) flag=true;
    else if(flag) organ_name=temp;
  }
  return organ_name;
}

/* Instance file: first line with the angles of the plan, then one deposition file per line.
 * Files of the same organ (one per group of angles) are merged in a single volume.
 * The organs are numbered in order of appearance. */
static vector<Volume> createVolumes (const string& organ_filename, const Collimator& collimator){
  ifstream organ_file(organ_filename.c_str(), ios::in);
  if (!organ_file) throw runtime_error("unable to open instance file: " + organ_filename);

  cout << "##Reading volume files." << endl;
  string line;
  getline(organ_file, line); //line of angles
  vector<string> depo_files;
  while (getline(organ_file, line)) {
    if (line.empty()) continue;
    cout << "##  " << line << endl;
    depo_files.push_back(line);
  }
  cout << "##  Read " << depo_files.size() << " files"<< endl;

  map<string, int> organ_index;
  vector<Volume> volumes;
  for (auto& f : depo_files){
    string organ_name = get_organ_name(f);
    if (organ_index.find(organ_name) == organ_index.end()) {
      organ_index[organ_name] = volumes.size();
      volumes.push_back(Volume(collimator));
    }
    volumes[organ_index[organ_name]].add_data(f);
  }
  return volumes;
}

int main(int argc, char** argv){
  int seed = time(NULL);
  int maxeval = 0;
  int max_apertures = 5;
  int max_intensity = 28;
  int perturbation_size = 0;
  double min_delta_eval = 0.0001;
  int switch_patience = 0;
  int sf_eval=0, of_eval=0;
  // parameters of the quadratic penalty function F (organs in order of appearance)
  vector<double> w={1,1,5};
  vector<double> Zmin={0,0,76};
  vector<double> Zmax={65,65,76};

  string path = ".";
  string file = "data/testinstance_0_70_140_210_280.txt";
  string file2 = "data/test_instance_coordinates.txt";

  args::ArgumentParser parser("********* IMRT-Light Solver *********",
    std::string("Example.\n ./AS --maxeval=10000 --path=. --seed=2 \\ \n")+
    "--neighborhoods=aperture,intensity     \\ \n"+
    "--epsilon=0.0001 \\ \n"+
    "--perturbation-size=3 \\ \n"+
    "--pr-neigh=0.2,1.0 \\ \n"+
    "--evals=eval_functions/gs_ils76.txt,eval_functions/gs_oar76.txt --sf=0 --of=1 \\ \n"+
    "--file-coord=data/Equidistantes/equidist-coord.txt \\ \n"+
    "--file-dep=data/Equidistantes/equidist00.txt \\ \n"+
    "--output-file=convergence_file.txt \\ \n"+
    "--output-fm=output/fluence_map_solution.txt");

  args::HelpFlag help(parser, "help", "Display this help menu", {'h', "help"});
  args::ValueFlag<int> _seed (parser, "int", "Seed  (" + to_string(seed)+")", {"seed"});

  args::Group budget (parser, "Budget options:");
  args::ValueFlag<int> _maxeval (budget, "int", "Number of evaluations (" + to_string(maxeval)+ ")", {"maxeval"});

  args::Group isetup (parser, "Initial collimator setup:");
  args::ValueFlag<string> _initial_intensity (isetup, "int|auto",
    "Uniform initial intensity of the beamlets (default: max-apertures). auto: the smallest one satisfying the "
    "tumor minimums of the objective function (GS), computed from the linearity of the dose", {"initial-intensity"});
  args::ValueFlag<int> _max_intensity (isetup, "int",
    "Maximum intensity of a beamlet (" + to_string(max_intensity)+")", {"max-intensity"});
  args::ValueFlag<int> _max_apertures (isetup, "int",
    "Number of apertures per angle (station) (" + to_string(max_apertures)+")", {"max-apertures"});

  args::Group neighborhoodsel (parser, "Neighborhood selection:");
  args::ValueFlag<string> _neighborhoods (neighborhoodsel , "string",
    "comma separated neighborhoods in local search (intensity|aperture|swap) (aperture,intensity)", {"neighborhoods"});

  args::Group accargs (parser, "Acceptation improvement:");
  args::ValueFlag<double> _min_delta_eval (accargs, "double",
    "Minimum delta eval for accepting the change (" + to_string(min_delta_eval) + ")", {"epsilon", "min-delta"});
  args::ValueFlag<string> _pr_neigh (accargs, "string",
    "Prop. of elements of each neighbourhood (1.0 by default)", {"pr-neigh"});

  args::Group perargs (parser, "Perturbation:");
  args::ValueFlag<string> _perturbation_type (perargs, "string",
    "Perturbation: mixed (random moves, default), merge (merge two adjacent levels of a random station, size times), "
    "flatten (a random station gets a single level, size times)", {"perturbation-type"});
  args::ValueFlag<int> _perturbation_size (perargs, "int",
    "Perturbation size  (" + to_string(perturbation_size)+")", {"perturbation-size"});

  args::Group objfunct (parser, "Evaluators:");
  args::ValueFlag<string> _evaluators (objfunct, "string", "Comma separated files with function+scores", {"evals"});
  args::ValueFlag<int> _sf_eval (objfunct, "int",
    "index of the search function used in ILS (F -> number of files)", {"sf"});
  args::ValueFlag<int> _of_eval (objfunct, "int",
    "index of the objective function (F -> number of files)", {"of"});
  args::ValueFlag<int> _switch_patience (objfunct, "int",
    "Number of accepted moves without improving OF before switching the search function to OF (0: never)",
    {"switch-patience"});
  args::ValueFlag<double> _sf_mix (objfunct, "double",
    "Search function = evaluator --sf + sf-mix * F (0: only --sf)", {"sf-mix"});
  args::Flag _targeted (objfunct, "bool",
    "Targeted neighborhoods: explore first the moves predicted to improve the search function (a GS evaluator)",
    {"targeted"});
  args::ValueFlag<int> _swap_cand (objfunct, "int",
    "Swap neighborhood: candidates to decrease/increase per station (6)", {"swap-candidates"});
  args::ValueFlag<int> _grad_every (objfunct, "int",
    "Targeted neighborhoods with F: accepted moves between gradient recomputations (20)", {"grad-every"});
  args::Flag _climb (objfunct, "bool",
    "While the plan is not admissible, explore first the level moves (needs --targeted)", {"climb-levels"});
  args::ValueFlag<double> _climb_after (objfunct, "double",
    "Like --climb-levels, but only after this fraction of the evaluation budget", {"climb-after"});
  args::Flag _rescue (objfunct, "bool",
    "If a local search ends in a non admissible plan, continue it with the objective function (needs --targeted)",
    {"rescue"});
  args::ValueFlag<string> _w (objfunct, "string", "Weights of the organs in F (1,1,5)", {"w"});
  args::ValueFlag<string> _zmin (objfunct, "string", "Minimum doses of the organs in F (0,0,76)", {"zmin"});
  args::ValueFlag<string> _zmax (objfunct, "string", "Maximum doses of the organs in F (65,65,76)", {"zmax"});

  args::Group io_opt (parser, "Input/Output options:");
  args::ValueFlag<string> _file  (io_opt, "string", "File with the deposition matrix", {"file-dep"});
  args::ValueFlag<string> _file2 (io_opt, "string", "File with the beam coordinates", {"file-coord"});
  args::ValueFlag<string> _path  (io_opt, "string",
    "Absolute path of the executable (if it is executed from other directory)", {"path"});
  args::ValueFlag<string> _output_file (io_opt, "string",
    "File to output all indicators for each accepted move (convergence)", {"output-file"});
  args::ValueFlag<string> _fm_output (io_opt, "string",
    "File to output the dose of every voxel of the best solution (one line per organ)", {"output-fm"});
  args::ValueFlag<string> _initial_plan (io_opt, "string",
    "File with the initial intensities: one line per station (in the order of the angles) with the integer intensity "
    "of each beamlet of the angle, in beamlet order (e.g. a rounded fluence map optimization solution)", {"initial-plan"});
  args::ValueFlag<string> _output_plan (io_opt, "string",
    "File to output the intensities of the best plan (same format as --initial-plan)", {"output-plan"});
  args::ValueFlag<string> _ils_trace (io_opt, "string",
    "File to output one line per ILS iteration (local search result after each perturbation)", {"ils-trace"});
  args::Flag _verbose (io_opt, "bool", "Verbose", {"verbose"});
  args::Flag _build_cache (io_opt, "bool",
    "Only read the instance (creating the binary cache of its deposition files) and exit", {"build-cache"});

  try {
    parser.ParseCLI(argc, argv);
  } catch (args::Help&) {
    std::cout << parser;
    return 0;
  } catch (args::Error& e) {
    std::cerr << e.what() << std::endl << parser;
    return 1;
  }

  if(_maxeval) maxeval = _maxeval.Get();
  if(_seed) seed = _seed.Get();
  if(_max_apertures) max_apertures=_max_apertures.Get();
  if(_max_intensity) max_intensity=_max_intensity.Get();
  if(_min_delta_eval) min_delta_eval=_min_delta_eval.Get();
  if(_perturbation_size) perturbation_size = _perturbation_size.Get();
  if(_switch_patience) switch_patience = _switch_patience.Get();
  if(_w) w = split_doubles(_w.Get());
  if(_zmin) Zmin = split_doubles(_zmin.Get());
  if(_zmax) Zmax = split_doubles(_zmax.Get());

  vector<NeighborhoodType> neighborhoods = {NeighborhoodType::aperture, NeighborhoodType::intensity};
  if(_neighborhoods){
    neighborhoods.clear();
    for(auto& nn : split(_neighborhoods.Get(), ',')){
      if (nn == "intensity") neighborhoods.push_back(NeighborhoodType::intensity);
      else if (nn == "aperture") neighborhoods.push_back(NeighborhoodType::aperture);
      else if (nn == "swap") neighborhoods.push_back(NeighborhoodType::swap);
      else { cerr << "unknown neighborhood: " << nn << endl; return 1; }
    }
  }

  vector<double> pr_neigh(neighborhoods.size(),1.0);
  if(_pr_neigh) pr_neigh = split_doubles(_pr_neigh.Get());
  if(pr_neigh.size() != neighborhoods.size()){
    cerr << "--pr-neigh must have one value per neighborhood" << endl;
    return 1;
  }

  if (_file) file=_file.Get();
  if (_file2) file2=_file2.Get();
  if (_path) path=_path.Get();
  if (chdir(path.c_str()) != 0) { cerr << "invalid path: " << path << endl; return 1; }
  mkdir("output", 0755);

  srand(seed);

  // Instance
  Collimator collimator (file2);
  vector<Volume> volumes = createVolumes (file, collimator);
  if(_build_cache){
    cout << "## Binary cache ready: " << file << endl;
    return 0;
  }

  // Evaluators: one per score file, and F as the last one
  FluenceMap fm(volumes, collimator);
  vector<Evaluator*> evaluators;
  if(_evaluators)
    for (auto& f: split(_evaluators.Get(), ','))
      evaluators.push_back(load_evaluator(fm, f));
  if(w.size()!=volumes.size() || Zmin.size()!=volumes.size() || Zmax.size()!=volumes.size()){
    cerr << "--w, --zmin and --zmax must have one value per organ (" << volumes.size() << ")" << endl;
    return 1;
  }
  evaluators.push_back(new EvaluatorF(fm,w,Zmin,Zmax));

  if(_sf_eval) sf_eval=_sf_eval.Get();
  if(_of_eval) of_eval=_of_eval.Get();
  if(sf_eval<0 || sf_eval>=evaluators.size() || of_eval<0 || of_eval>=evaluators.size()){
    cerr << "--sf and --of must be in [0," << evaluators.size()-1 << "]" << endl;
    return 1;
  }

  ofstream output_stream;
  if(_output_file) output_stream.open (_output_file.Get().c_str(), ios::out);

  // Angles of the plan: first line of the instance file (all the angles of the collimator if empty)
  ifstream _ang_file(file.c_str(), ios::in);
  string angles_str;
  getline(_ang_file, angles_str);
  _ang_file.close();
  list<int> bac = get_angles(angles_str);
  if(bac.empty()) bac = collimator.getAngles();

  cout << endl << "##*********************************** INFO *********************************" << endl;
  cout << "##   Evaluations: " << maxeval << endl;
  cout << "##   Seed: " << seed << endl;
  cout << "##   Apertures: " << max_apertures << endl;
  cout << "##   Max intensity: " << max_intensity << endl;
  cout << "##   Neighborhoods:";
  for(auto n:neighborhoods) cout << ((n == NeighborhoodType::intensity)? " intensity" : (n == NeighborhoodType::swap)? " swap" : " aperture");
  cout << endl << "##   pr_neigh:";
  for(double b:pr_neigh) cout << " " << b;
  cout << endl << "##   Perturbation size: " << perturbation_size << endl;
  cout << "##   Angles:";
  for (int a : bac) cout << " " << a;
  cout << endl << "##   Volumes: " << volumes.size() << endl;
  cout << "##********************************** SEARCH ********************************" << endl;

  std::clock_t begin_time = clock();
  int used_evaluations=0;

  int initial_intensity = -1;
  if(_initial_intensity){
    if(_initial_intensity.Get() == "auto"){
      EvaluatorGS* gs = dynamic_cast<EvaluatorGS*>(evaluators[of_eval]);
      if(!gs){ cerr << "--initial-intensity=auto needs a GS objective function" << endl; return 1; }
      Plan P0 (collimator, bac, max_apertures, max_intensity);
      gs->eval(P0);
      double ratio = 0.0;  // the doses scale linearly with the uniform intensity
      for(auto& sc : gs->scores)
        if(sc.min_value > 0) ratio = max(ratio, sc.min_value/sc.value);
      initial_intensity = min(max_intensity, (int) ceil(max_apertures*ratio - 1e-9));
    }else initial_intensity = stoi(_initial_intensity.Get());
    cout << "##   Initial intensity: " << initial_intensity << endl;
  }
  Plan P (collimator, bac, max_apertures, max_intensity, initial_intensity);
  if(_initial_plan){
    ifstream in(_initial_plan.Get());
    if(!in) { cerr << "unable to open " << _initial_plan.Get() << endl; return 1; }
    for(Station* s : P.get_stations()){
      string line;
      if(!getline(in, line)) { cerr << "missing line for angle " << s->getAngle() << " in --initial-plan" << endl; return 1; }
      stringstream ss(line);
      for(auto& bp : s->beam2pos){
        int v;
        if(!(ss >> v) || v < 0 || v > max_intensity) { cerr << "bad intensity in --initial-plan (angle " << s->getAngle() << ")" << endl; return 1; }
        s->change_intensity(bp.second.first, bp.second.second, v);
      }
    }
    for(Station* s : P.get_stations())
      if((int) s->int2nb.size() > max_apertures)
        cerr << "warning: angle " << s->getAngle() << " has " << s->int2nb.size() << " intensity levels (> max apertures)" << endl;
    cout << "##   Initial plan: " << _initial_plan.Get() << endl;
  }

  Evaluator* sf = NULL;
  if(_sf_mix && _sf_mix.Get()!=0.0)
    sf = new EvaluatorSum(fm, {evaluators[sf_eval], evaluators.back()}, {1.0, _sf_mix.Get()});

  cout << "## Initial solution: " << ((sf)? sf : evaluators[sf_eval])->eval(P) << endl;
  ILS ils(evaluators, sf_eval, of_eval, sf);
  if(_targeted){
    EvaluatorGS* gs = dynamic_cast<EvaluatorGS*>(evaluators[sf_eval]);
    if(gs) ils.set_targeted(gs);
    else if(dynamic_cast<EvaluatorF*>(evaluators[sf_eval]))
      ils.set_targeted_F(evaluators[sf_eval], (_grad_every)? _grad_every.Get() : 20);
    else { cerr << "--targeted needs a GS or F evaluator as search function" << endl; return 1; }
  }
  if(_climb || _climb_after){
    if(!_targeted){ cerr << "--climb-levels and --climb-after need --targeted" << endl; return 1; }
    ils.climb_levels = true;
    if(_climb_after) ils.climb_after = _climb_after.Get();
  }
  if(_rescue){
    if(!_targeted){ cerr << "--rescue needs --targeted" << endl; return 1; }
    ils.rescue = true;
  }
  for(auto n:neighborhoods)
    if(n == NeighborhoodType::swap && !_targeted){ cerr << "the swap neighborhood needs --targeted" << endl; return 1; }
  if(_swap_cand) ils.set_swap_candidates(_swap_cand.Get());
  if(_perturbation_type) ils.perturbation_type = _perturbation_type.Get();
  ofstream trace_stream;
  if(_ils_trace){ trace_stream.open(_ils_trace.Get()); ils.trace = &trace_stream; }
  ils.iteratedLocalSearch(P, maxeval, neighborhoods, pr_neigh, perturbation_size,
                          min_delta_eval, switch_patience, output_stream, used_evaluations,
                          begin_time, _verbose);

  // Re-evaluate the best plan w.r.t. the objective function
  Plan& best = (ils.best_plan_of)? *ils.best_plan_of : P;
  evaluators[of_eval]->eval(best);
  for(auto ev:evaluators) if(ev!=evaluators[of_eval]) ev->incremental_eval();

  if (output_stream.is_open()){
    double used_time = double(clock() - begin_time) / CLOCKS_PER_SEC;
    output_stream <<  used_evaluations <<";";
    output_stream <<  used_time <<";";
    if(dynamic_cast<EvaluatorGS*>(evaluators[of_eval]))
      for (auto& score : dynamic_cast<EvaluatorGS*>(evaluators[of_eval])->scores )
        output_stream << score.value << ";";
    for(auto ev:evaluators)
      output_stream << ev->get_evaluation() << ";";
    output_stream << endl;
  }

  if(_output_plan) {
    ofstream out(_output_plan.Get());
    for(Station* s : best.get_stations()){
      bool first = true;
      for(auto& bp : s->beam2pos){ out << (first? "" : " ") << s->getIntensity(bp.first); first = false; }
      out << endl;
    }
  }

  if(_fm_output) {
    ofstream output_fm_stream(_fm_output.Get().c_str(), ios::out);
    for(auto& organ : fm.getFM()){
      for(double d : organ) output_fm_stream << d << ",";
      output_fm_stream << endl;
    }
  }

  double best_of = (ils.best_plan_of)? ils.best_evals[of_eval] : evaluators[of_eval]->get_evaluation();
  if(ils.rescues) cout << "## Rescues: " << ils.rescues << endl;
  cout << "## Best solution found: " << best_of << endl;

  for(auto ev:evaluators) delete ev;
  delete sf;
  return 0;
}
