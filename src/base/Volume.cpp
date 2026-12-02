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

#include <cstdio>
#include <cstdint>
#include <unistd.h>
#include <sys/stat.h>

#include "Volume.h"
#include "../tools/Matrix.h"

using namespace maths;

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
  if(angles.empty()) angles = collimator.getAngles();

  string cache_file = file + ".bin";
  if (read_cache(cache_file, file, angles)) return;

  string file_map_voxels=file;
  file_map_voxels = std::regex_replace(file_map_voxels, std::regex("_DDM_"), "_voxelIndex");
  file_map_voxels = std::regex_replace(file_map_voxels, std::regex("-DDM_"), "-voxelIndex_");
  file_map_voxels = std::regex_replace(file_map_voxels, std::regex(".dat"), ".txt");
  read_text(file, file_map_voxels, angles);
  write_cache(cache_file, file, angles);
}

/* file: AMPL-like deposition file. A header line, then one line per voxel
 *       (voxel id followed by the doses of the beamlets of every angle, in order)
 *       and a final line (';').
 * file_map_voxels: lines "line id row" mapping each line of the deposition file to a voxel (row)
 */
void Volume::read_text(string file, string file_map_voxels, const list<int>& angles) {
  cout << "reading file " << file << "..." <<endl;
  cout << "reading file " << file_map_voxels << "..." <<endl;

  ifstream myfile (file, ios::binary);
  ifstream indexfile (file_map_voxels);
  if (!myfile.is_open() || !indexfile.is_open())
    throw runtime_error("error reading file: " + file + " or " + file_map_voxels);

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

  // dense matrices
  vector<int> ang_list(angles.begin(), angles.end());
  vector<int> ang_size;
  vector<Matrix> M;
  for(int a : ang_list){
    ang_size.push_back(collimator.getNangleBeamlets(a));
    M.push_back(Matrix(nb_voxels, ang_size.back()));
  }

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
      M[a](r,j)=v;
      j++;
      p = strchr(end, '\t');
    }
  }

  // sparse columns
  for(int a=0; a<ang_list.size(); a++){
    SparseDeposition& cols = D[ang_list[a]];
    cols.assign(ang_size[a], vector< pair<int,double> >());
    for(int k=0; k<nb_voxels; k++)
      for(int b=0; b<ang_size[a]; b++)
        if(M[a](k,b) != 0.0) cols[b].push_back(make_pair(k, M[a](k,b)));
  }
}

/* Binary cache:
 *  magic "IMRTDEP1", source size (int64), source mtime (int64), nb_voxels (int32), nb_angles (int32),
 *  for each angle: angle (int32), nb_beamlets (int32),
 *    for each beamlet: nnz (int32), nnz x (voxel int32, dose double)
 */
static const char CACHE_MAGIC[8] = {'I','M','R','T','D','E','P','1'};

static bool source_stamp(const string& file, int64_t& size, int64_t& mtime){
  struct stat st;
  if (stat(file.c_str(), &st) != 0) return false;
  size = st.st_size; mtime = st.st_mtime;
  return true;
}

bool Volume::read_cache(const string& cache_file, const string& source_file, const list<int>& angles){
  FILE* f = fopen(cache_file.c_str(), "rb");
  if (!f) return false;

  bool ok = true;
  char magic[8];
  int64_t size, mtime, src_size, src_mtime;
  int32_t nv, na;
  ok = fread(magic,1,8,f)==8 && memcmp(magic, CACHE_MAGIC, 8)==0
    && fread(&size,8,1,f)==1 && fread(&mtime,8,1,f)==1
    && source_stamp(source_file, src_size, src_mtime) && size==src_size && mtime==src_mtime
    && fread(&nv,4,1,f)==1 && fread(&na,4,1,f)==1 && na==(int)angles.size();

  map<int, SparseDeposition> cached;
  auto ang = angles.begin();
  for(int a=0; ok && a<na; a++, ang++){
    int32_t angle, nb;
    ok = fread(&angle,4,1,f)==1 && fread(&nb,4,1,f)==1
      && angle==*ang && nb==collimator.getNangleBeamlets(angle);
    SparseDeposition& cols = cached[angle];
    if (ok) cols.resize(nb);
    for(int b=0; ok && b<nb; b++){
      int32_t nnz;
      ok = fread(&nnz,4,1,f)==1 && nnz>=0;
      if (!ok) break;
      cols[b].resize(nnz);
      for(auto& kd : cols[b]){
        int32_t k;
        if (fread(&k,4,1,f)!=1 || fread(&kd.second,8,1,f)!=1) { ok=false; break; }
        kd.first = k;
      }
    }
  }
  fclose(f);
  if (!ok) return false;

  cout << "reading file " << cache_file << "..." <<endl;
  nb_voxels = nv;
  for(auto& c : cached) D[c.first] = std::move(c.second);
  return true;
}

void Volume::write_cache(const string& cache_file, const string& source_file, const list<int>& angles) const{
  int64_t size, mtime;
  if (!source_stamp(source_file, size, mtime)) return;

  // write to a temporary file and rename it (safe with parallel runs)
  string tmp = cache_file + ".tmp" + to_string(getpid());
  FILE* f = fopen(tmp.c_str(), "wb");
  if (!f) return;

  bool ok = fwrite(CACHE_MAGIC,1,8,f)==8 && fwrite(&size,8,1,f)==1 && fwrite(&mtime,8,1,f)==1;
  int32_t nv = nb_voxels, na = angles.size();
  ok = ok && fwrite(&nv,4,1,f)==1 && fwrite(&na,4,1,f)==1;
  for(int angle : angles){
    const SparseDeposition& cols = D.at(angle);
    int32_t ang = angle, nb = cols.size();
    ok = ok && fwrite(&ang,4,1,f)==1 && fwrite(&nb,4,1,f)==1;
    for(auto& col : cols){
      int32_t nnz = col.size();
      ok = ok && fwrite(&nnz,4,1,f)==1;
      for(auto& kd : col){
        int32_t k = kd.first;
        ok = ok && fwrite(&k,4,1,f)==1 && fwrite(&kd.second,8,1,f)==1;
      }
    }
  }
  ok = (fclose(f)==0) && ok;
  if (!ok || rename(tmp.c_str(), cache_file.c_str()) != 0) remove(tmp.c_str());
}

}
