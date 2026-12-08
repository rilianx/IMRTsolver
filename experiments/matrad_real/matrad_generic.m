% Real matRad (Octave + IPOPT) on our CERR/TRT dose matrices (export_instance.py): builds matRad's dij, stf and cst
% from the deposition matrices of bladder, rectum and PTV and the beamlet positions (10 mm), and runs the standard
% photon workflow: fluence optimization (IPOPT) -> Xia-Verhey sequencing (5 levels) -> direct aperture optimization.
% Objectives (MATRAD_OBJ unset): those distributed with matRad's prostate case (CORT, 68 Gy) scaled to the 76 Gy prescription of the GS:
% PTV squared deviation 76 Gy (penalty 1000), bladder and rectum squared overdosing above 50*76/68 Gy (penalty 300).
% MATRAD_OBJ=wb,wr,tb,tr,dref,whot,dhot: the objectives of matrad_baseline.py (e.g. its irace elite).
%   octave-cli matrad_generic.m <matRad dir> <out_dir> <in1.mat> [<in2.mat> ...]
args = argv(); addpath(args{1}); matRad_rc;
c = MatRad_Config.instance(); c.disableGUI = true; c.logLevel = 1;
outdir = args{2};
for f = 3:numel(args)
  [~, name] = fileparts(args{f}); outf = fullfile(outdir, [name '.mat']);
  if exist(outf, 'file'), continue; end
  in = load(args{f}); D = in.D; nvox = size(D, 1);
  m = ceil(nvox / 4); D = [D; sparse(4 * m - nvox, size(D, 2))];
  grid = struct('resolution', struct('x', 1, 'y', 1, 'z', 1), 'x', 1:2, 'y', 1:m, 'z', 1:2, ...
                'dimensions', [m 2 2], 'numOfVoxels', 4 * m, 'cubeCoordOffset', [0 0 0]);
  rp = in.rayPos; if ~iscell(rp), rp = num2cell(rp, [2 3]); end
  nbeams = numel(rp); stf = struct([]); beamNum = []; rayNum = []; bixelNum = []; nrays = zeros(1, nbeams);
  for b = 1:nbeams
    P = rp{b}; P = reshape(P, [], 3); nrays(b) = size(P, 1);
    s = struct('gantryAngle', in.angles(b), 'couchAngle', 0, 'isoCenter', [0 0 0], 'bixelWidth', 10, ...
               'radiationMode', 'photons', 'machine', 'Generic', 'SAD', 1000, 'SCD', 500, 'sourcePoint_bev', [0 -1000 0], ...
               'numOfRays', nrays(b), 'sourcePoint', [0 -1000 0], 'numOfBixelsPerRay', ones(1, nrays(b)), ...
               'totalNumOfBixels', nrays(b));
    for j = 1:nrays(b)
      s.ray(j).rayPos_bev = P(j, :); s.ray(j).rayPos = P(j, :); s.ray(j).targetPoint_bev = P(j, :) + [0 2000 0];
      s.ray(j).targetPoint = s.ray(j).targetPoint_bev; s.ray(j).energy = 6;
    end
    if b == 1, stf = s; else, stf(b) = s; end
    beamNum = [beamNum; b * ones(nrays(b), 1)]; rayNum = [rayNum; (1:nrays(b))']; bixelNum = [bixelNum; ones(nrays(b), 1)];
  end
  dij = struct('ctGrid', grid, 'doseGrid', grid, 'numOfBeams', nbeams, 'numOfScenarios', 1, 'numOfRaysPerBeam', nrays, ...
               'totalNumOfBixels', size(D, 2), 'totalNumOfRays', size(D, 2), 'bixelNum', bixelNum, 'rayNum', rayNum, ...
               'beamNum', beamNum, 'minMU', zeros(size(D, 2), 1), 'maxMU', inf(size(D, 2), 1), 'numParticlesPerMU', 1e6 * ones(size(D, 2), 1));
  dij.physicalDose = {D};
  nb = double(in.nb); nr = double(in.nr); np = double(in.npv);
  prop = @(p) struct('Priority', p, 'alphaX', 0.1, 'betaX', 0.05, 'Visible', 1, 'visibleColor', [1 0 0]);
  q = getenv('MATRAD_OBJ');  % optional tuned objectives: wb,wr,tb,tr,dref,whot,dhot as in matrad_baseline.py
  if isempty(q)
    thr = 50 * 76 / 68;
    cst = {0, 'Bladder', 'OAR', {(1:nb)'}, prop(2), {struct(DoseObjectives.matRad_SquaredOverdosing(300, thr))};
           1, 'Rectum', 'OAR', {(nb + (1:nr))'}, prop(2), {struct(DoseObjectives.matRad_SquaredOverdosing(300, thr))};
           2, 'PTV', 'TARGET', {(nb + nr + (1:np))'}, prop(1), {struct(DoseObjectives.matRad_SquaredDeviation(1000, 76))}};
  else  % matRad's objectives are penalty/n * sum: penalty 1000 * the relative weights of matrad_baseline.py
    v = str2double(strsplit(q, ','));
    cst = {0, 'Bladder', 'OAR', {(1:nb)'}, prop(2), {struct(DoseObjectives.matRad_SquaredOverdosing(1000 * v(1), v(3)))};
           1, 'Rectum', 'OAR', {(nb + (1:nr))'}, prop(2), {struct(DoseObjectives.matRad_SquaredOverdosing(1000 * v(2), v(4)))};
           2, 'PTV', 'TARGET', {(nb + nr + (1:np))'}, prop(1), {struct(DoseObjectives.matRad_SquaredDeviation(1000, v(5))), ...
              struct(DoseObjectives.matRad_SquaredOverdosing(1000 * v(6), v(7)))}};
  end
  pln = struct('radiationMode', 'photons', 'machine', 'Generic', 'numOfFractions', 1, 'bioModel', 'none', 'multScen', 'nomScen');
  pln.propStf = struct('gantryAngles', in.angles(:)', 'couchAngles', zeros(1, nbeams), 'bixelWidth', 10, 'isoCenter', [0 0 0]);
  pln.propOpt = struct('optimizer', 'IPOPT', 'quantityOpt', 'physicalDose', 'runDAO', true);
  lev = 5; if ~isempty(getenv('MATRAD_SEQLEVEL')), lev = str2double(getenv('MATRAD_SEQLEVEL')); end  % complexity-matched runs
  pln.propSeq = struct('runSequencing', true, 'sequencer', 'xia', 'sequencingLevel', lev);
  t1 = tic; r = matRad_fluenceOptimization(dij, cst, pln); tfmo = toc(t1); w_fmo = r.w;
  t2 = tic; r = matRad_sequencing(r, stf, dij, pln); tseq = toc(t2); w_seq = r.w;
  nshapes = r.apertureInfo.totalNumOfShapes; mu_seq = sum(arrayfun(@(b) sum([b.shape.weight]), r.apertureInfo.beam));
  global MUPEN_LAMBDA; MUPEN_LAMBDA = [];  % MU penalty (mu_penalty.patch, env MATRAD_MUPEN), reset per instance
  t3 = tic; [~, optimizer] = matRad_directApertureOptimization(dij, cst, r.apertureInfo, r, pln); tdao = toc(t3);
  ai = matRad_OptimizationProblemDAO.matRad_daoVec2ApertureInfo(r.apertureInfo, optimizer.wResult);  % see matrad_cort.m
  w_dao = ai.bixelWeights; mu_dao = sum(arrayfun(@(b) sum([b.shape.weight]), ai.beam));
  nshapes_dao = sum(arrayfun(@(b) sum([b.shape.weight] > 1e-6 * max([[b.shape.weight] 1e-12])), ai.beam));
  save('-v7', outf, 'w_fmo', 'w_seq', 'w_dao', 'nshapes', 'nshapes_dao', 'mu_seq', 'mu_dao', 'tfmo', 'tseq', 'tdao');
  printf('%s shapes %d/%d mu %.1f/%.1f t %.0f %.0f %.0f\n', name, nshapes, nshapes_dao, mu_seq, mu_dao, tfmo, tseq, tdao); fflush(stdout);
end
