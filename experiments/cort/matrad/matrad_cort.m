% Real matRad (Octave + IPOPT) on the CORT prostate case, same geometry as experiments/cort/build_cort.py:
% 5 beams 0:72:288, 10 mm bixels, 3 mm dose grid, generic 6 MV photons, PTV_56 removed (PTV_68 only target).
% Objectives: those shipped with PROSTATE.mat (matRad defaults), or GS-aligned extras with mode 'gs'.
% Fluence optimization (IPOPT) -> Xia-Verhey sequencing, 5 levels -> direct aperture optimization (DAO).
%   octave-cli matrad_cort.m <matRad dir> <PROSTATE.mat> <out.mat> [mode]
args = argv(); addpath(args{1}); matRad_rc;
matRad_cfg = MatRad_Config.instance(); matRad_cfg.disableGUI = true; matRad_cfg.logLevel = 3;  % IPOPT log
load(args{2}); out = args{3}; mode = 'default'; if numel(args) > 3, mode = args{4}; end
keep = ~strcmp(cst(:,2), 'PTV_56'); cst = cst(keep,:);
for i = 1:size(cst,1)
  for j = 1:numel(cst{i,6})
    o = cst{i,6}{j}; printf('%s: %s %s penalty %g\n', cst{i,2}, o.className, mat2str(cell2mat(o.parameters)), o.penalty);
  end
end
if strcmp(mode, 'gs')  % GS-aligned: mean dose objectives on bladder and rectum, rectum max DVH (V63 <= 15 %)
  ib = find(strcmp(cst(:,2),'Bladder')); ir = find(strcmp(cst(:,2),'Rectum'));
  cst{ib,6}{end+1} = struct(DoseObjectives.matRad_MeanDose(100, 0));
  cst{ir,6}{end+1} = struct(DoseObjectives.matRad_MeanDose(100, 0));
  cst{ir,6}{end+1} = struct(DoseObjectives.matRad_MaxDVH(300, 63.4, 15));
end
pln.radiationMode = 'photons'; pln.machine = 'Generic'; pln.numOfFractions = 30;
pln.propStf.gantryAngles = 0:72:288; pln.propStf.couchAngles = zeros(1,5); pln.propStf.bixelWidth = 10;
pln.propStf.isoCenter = matRad_getIsoCenter(cst, ct, 0);
pln.bioModel = 'none'; pln.multScen = 'nomScen';
pln.propDoseCalc.doseGrid.resolution = struct('x',3,'y',3,'z',3);
pln.propOpt.optimizer = 'IPOPT'; pln.propOpt.quantityOpt = 'physicalDose';
pln.propSeq.runSequencing = true; pln.propSeq.sequencer = 'xia'; pln.propSeq.sequencingLevel = 5;
pln.propOpt.runDAO = true;
t0 = tic; stf = matRad_generateStf(ct, cst, pln);
dij = matRad_calcDoseInfluence(ct, cst, stf, pln); tdij = toc(t0);
t1 = tic; r = matRad_fluenceOptimization(dij, cst, pln); tfmo = toc(t1);
dose_fmo = r.physicalDose; w_fmo = r.w;
t2 = tic; r = matRad_sequencing(r, stf, dij, pln); tseq = toc(t2);
dose_seq = r.physicalDose; nshapes_seq = r.apertureInfo.totalNumOfShapes;
mu_seq = sum(arrayfun(@(b) sum([b.shape.weight]), r.apertureInfo.beam));
t3 = tic; [~, optimizer] = matRad_directApertureOptimization(dij, cst, r.apertureInfo, r, pln); tdao = toc(t3);
% matRad (master 008bfd7) assigns the DAO result to a local variable and returns its input unchanged: rebuild it
ai = matRad_OptimizationProblemDAO.matRad_daoVec2ApertureInfo(r.apertureInfo, optimizer.wResult);
r = matRad_calcCubes(ai.bixelWeights, dij); r.w = ai.bixelWeights; r.apertureInfo = ai;
dose_dao = r.physicalDose; nshapes_dao = r.apertureInfo.totalNumOfShapes;
mu_dao = sum(arrayfun(@(b) sum([b.shape.weight]), r.apertureInfo.beam)); w_dao = r.w;
nbix = dij.totalNumOfBixels; cubeDim = ct.cubeDim;
save('-v7', out, 'dose_fmo', 'dose_seq', 'dose_dao', 'w_fmo', 'w_dao', 'nshapes_seq', 'nshapes_dao', 'mu_seq', 'mu_dao', ...
     'tdij', 'tfmo', 'tseq', 'tdao', 'nbix', 'cubeDim', 'mode');
printf('done bixels %d shapes seq %d dao %d mu seq %g dao %g times dij %.0f fmo %.0f seq %.0f dao %.0f\n', ...
       nbix, nshapes_seq, nshapes_dao, mu_seq, mu_dao, tdij, tfmo, tseq, tdao);
