% Exports matRad's dose influence matrix of the CORT plan of matrad_cort.m (same stf and dose grid) restricted to the
% voxels of our instance, so that all methods can be compared on the same dose engine.
%   octave-cli export_dij.m <matRad dir> <PROSTATE.mat> <out.mat>
args = argv(); addpath(args{1}); matRad_rc;
matRad_cfg = MatRad_Config.instance(); matRad_cfg.disableGUI = true; matRad_cfg.logLevel = 1;
load(args{2}); cst = cst(~strcmp(cst(:,2), 'PTV_56'),:);
pln.radiationMode = 'photons'; pln.machine = 'Generic'; pln.numOfFractions = 30;
pln.propStf.gantryAngles = 0:72:288; pln.propStf.couchAngles = zeros(1,5); pln.propStf.bixelWidth = 10;
pln.propStf.isoCenter = matRad_getIsoCenter(cst, ct, 0);
pln.bioModel = 'none'; pln.multScen = 'nomScen';
pln.propDoseCalc.doseGrid.resolution = struct('x',3,'y',3,'z',3);
stf = matRad_generateStf(ct, cst, pln);
dij = matRad_calcDoseInfluence(ct, cst, stf, pln);
D = dij.physicalDose{1}; ctRes = [ct.resolution.x ct.resolution.y ct.resolution.z]; ctDim = ct.cubeDim;
doseDim = dij.doseGrid.dimensions; doseRes = [dij.doseGrid.resolution.x dij.doseGrid.resolution.y dij.doseGrid.resolution.z];
rayPos = {}; for b = 1:numel(stf), rayPos{b} = vertcat(stf(b).ray.rayPos_bev); end
save('-v7', args{3}, 'D', 'ctRes', 'ctDim', 'doseDim', 'doseRes', 'rayPos');
printf('done %d x %d nnz %d ctDim %s doseDim %s\n', size(D,1), size(D,2), nnz(D), mat2str(ctDim), mat2str(doseDim));
