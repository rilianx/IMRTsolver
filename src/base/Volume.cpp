/*
 * Volume.cpp
 *
 *  Created on: 22 may. 2018
 *      Author: leslie
 */

#include <regex>
#include <cstring>
#include <cstdlib>
#include <iterator>
#include <vector>
#include <fstream>
#include <sstream>
#include <iostream>
#include <algorithm>
#include <stdexcept>

#include "Volume.h"

namespace imrt {

list<int> get_angles(string str) {
  list<int> angles;
  std::replace(str.begin(), str.end(), '_', ' ');
  std::replace(str.begin(), str.end(), '-', ' ');
  std::replace(str.begin(), str.end(), '/', ' ');
  stringstream ss(str);
  string temp;
  while (ss >> temp) {
    int found;
    if (stringstream(temp) >> found) angles.push_back(found);
  }
  return angles;
}

void Volume::add_data(string file){
  list<int> angles = get_angles(file);
  string file_map_voxels=file;
  file_map_voxels = std::regex_replace(file_map_voxels, std::regex("_DDM_"), "_voxelIndex");
  file_map_voxels = std::regex_replace(file_map_voxels, std::regex("-DDM_"), "-voxelIndex_");
  file_map_voxels = std::regex_replace(file_map_voxels, std::regex(".dat"), ".txt");
  set_data(file, file_map_voxels, angles);
}

/* file: AMPL-like deposition file. A header line, then one line per voxel
 *       (voxel id followed by the doses of the beamlets of every angle, in order)
 *       and a final line (';').
 * file_map_voxels: lines "line id row" mapping each line of the deposition file to a voxel (row)
 */
void Volume::set_data(string file, string file_map_voxels, list<int> angles) {
  cout << "reading file " << file << "..." <<endl;
  cout << "reading file " << file_map_voxels << "..." <<endl;

  ifstream myfile (file, ios::binary);
  ifstream indexfile (file_map_voxels);
  if (!myfile.is_open() || !indexfile.is_open())
    throw runtime_error("error reading file: " + file + " or " + file_map_voxels);

  if(angles.size()==0) angles=collimator.getAngles();

  // whole file in memory, split in lines
  string content((istreambuf_iterator<char>(myfile)), istreambuf_iterator<char>());
  myfile.close();
  vector<const char*> lines;
  for(size_t pos = content.find('\n'); pos != string::npos && pos+1 < content.size(); pos = content.find('\n', pos+1)){
    content[pos] = '\0';
    lines.push_back(&content[pos+1]); //the first line (header) is skipped
  }
  if(!content.empty() && content.back()=='\n') content.back()='\0';

  map<int,int> line2row;
  for(size_t l=0; l<lines.size(); l++){
    int lin, id, row;
    indexfile >> lin >> id >> row;
    line2row[row]=lin-1;
  }
  nb_voxels = lines.size()-1; // the last line is not a voxel

  for(auto angle:angles)
    D[angle]=Matrix(nb_voxels, collimator.getNangleBeamlets(angle));

  vector<int> ang_list(angles.begin(), angles.end());
  vector<int> ang_size;
  for(int a : ang_list) ang_size.push_back(collimator.getNangleBeamlets(a));

  for (int i=0; i<nb_voxels; i++) {
    const char* p = strchr(lines[i], '\t'); // skip the voxel id
    int a=0, j=0;
    int r = line2row[i];
    while (p && *p == '\t') {
      p++;
      if (*p == '\0') break; // trailing tab
      const char* end;
      double v;
      if (p[0]=='0' && p[1]=='.' && p[2]=='0' && (p[3]=='\t' || p[3]=='\0')) { v=0.0; end=p+3; } // fast path
      else { char* e; v = strtod(p, &e); end=e; }
      if (j >= ang_size[a]) { a++; j=0; }
      D[ ang_list[a] ](r,j)=v;
      j++;
      p = strchr(end, '\t');
    }
  }
}

}
