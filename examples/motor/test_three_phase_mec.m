% TEST_THREE_PHASE_MEC
% Uses motor.fem and motor.ans in this folder and the library in ../../matlab.
clear; clc;
% Make the MEC library and this example folder available.
here = fileparts(mfilename('fullpath'));
if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'matlab'));
cd(here);

% The FEMM model has one turn per coil side (block-label turns = +/-1).
% Set this to the real machine's turns per coil side. With 1 turn, 5 A gives
% 5 A-turns per slot against roughly 3,200 A-turns of magnet MMF, so the
% loaded results would be almost pure cogging. femm_operating_point.lua
% passes the same value to FEMM.
turnsPerCoilSide = 100;

opts=struct('verbose',true,'maxNonlinearIterations',80, ...
    'nonlinearTolerance',2e-4,'computeTorque',true,'torqueBins',720);
mec=extract_mesh_mec('motor.fem','motor.ans',opts);

fprintf('\nFEMM winding map\n');
for k=1:numel(mec.model.circuitOrder)
    fprintf('  Circuit %d: %s\n',k,mec.model.circuitOrder{k});
end
fprintf('  Winding block labels: %d\n',mec.validation.windingLabelCount);
fprintf('  Dual point: %s (obtuse triangles %.1f %%, non-Delaunay edges %.2f %%)\n', ...
    mec.validation.dualPoint,100*mec.validation.obtuseTriangleFraction, ...
    100*mec.validation.nonDelaunayOrdinaryEdgeFraction);
assert(mec.validation.windingLabelCount>=6, ...
    'Expected six circuit-assigned winding regions in the supplied FEMM model.');

% 1) Baseline validation against the supplied ANS file: zero current, zero angle.
baseCmd=struct('rotorAngle_deg',0,'circuitCurrents_A',[0 0 0]);
[mecBase,baseExc]=prepare_mec_operating_point(mec,baseCmd);
solBase=solve_mesh_mec(mecBase,opts);
baseCmp=compare_mec_femm(mec,solBase,opts);
if ~solBase.converged, warning('Baseline nonlinear solve did not converge.'); end

% 2) Consistency checks.
%  a) Rotating the rotor by one whole sector (180 deg) is an exact symmetry.
q=opts; q.verbose=false; q.initialCellBown_T=solBase.cellBown_T;
[m180,~]=prepare_mec_operating_point(mec,struct('rotorAngle_deg',180,'circuitCurrents_A',[0 0 0]));
s180=solve_mesh_mec(m180,q);
dT180=abs(s180.torqueNm-solBase.torqueNm);
fprintf('\nPeriodicity check: T(0)=%.6g, T(180)=%.6g N.m (|diff| %.2e)\n', ...
    solBase.torqueNm,s180.torqueNm,dT180);
% Agreement is limited only by the nonlinear tolerance (exact for a linear solve).
assert(dT180<10*opts.nonlinearTolerance*max(1,abs(solBase.torqueNm)),'Rotor rotation by one sector is not exact.');

% 3) Signed three-phase current injection.
cmd=struct('rotorAngle_deg',0,'phaseCurrents_A',[5 -2.5 -2.5], ...
    'windingTurnsScale',turnsPerCoilSide);
[mecLoad,exc]=prepare_mec_operating_point(mec,cmd);
assert(exc.windingSourceCount>=6,'No winding current sources were mapped.');
assert(max(abs(mecLoad.network.branchMMF_winding_At))>0, ...
    'Nonzero phase currents did not produce winding MMF sources.');
%  b) Ampere's law on loops once around the sector (net enclosed current 0).
Nl=mecLoad.network; rr=sqrt(sum(Nl.cellCentroids.^2,2));
cGap=mec_check_ampere(Nl,Nl.torqueAirgapCellMask);
cYoke=mec_check_ampere(Nl,Nl.cellIsStatorIron & rr>0.083);
fprintf('Ampere check (winding MMF around the sector): air gap %.2e At, stator yoke %.2e At\n',cGap,cYoke);
assert(abs(cGap)<1e-9*turnsPerCoilSide*5 && abs(cYoke)<1e-9*turnsPerCoilSide*5, ...
    'Winding source violates Ampere''s law on a sector loop.');
solLoad=solve_mesh_mec(mecLoad,q);
fprintf('\nLoaded operating point (%g turns per coil side)\n',turnsPerCoilSide);
fprintf('  Ia/Ib/Ic: %.4f / %.4f / %.4f A\n',exc.phaseCurrents_A);
fprintf('  max |F_winding|: %.6g A-turn\n',max(abs(solLoad.branchMMF_winding_At)));
fprintf('  MEC torque: %.6g N.m, converged=%d\n',solLoad.torqueNm,solLoad.converged);

% 4) Rotor-position-dependent current-controlled dq sweep over one pole pitch.
%    theta0_deg='auto' puts id on the rotor d-axis (about -30 deg for motor.fem).
drive=struct('id_A',0,'iq_A',5,'polePairs',10,'theta0_deg','auto', ...
    'windingTurnsScale',turnsPerCoilSide, ...
    'phaseCircuitNames',{{'Circs0','Circs1','Circs2'}});
[theta0,dqInfo]=mec_dq_theta0(mec,drive.phaseCircuitNames,drive.polePairs);
fprintf('\ndq alignment: phase axes A/B/C = %.2f / %.2f / %.2f el.deg, rotor d-axis %.2f el.deg\n', ...
    dqInfo.phaseAxis_eldeg,dqInfo.rotorDAxis_eldeg);
fprintf('  theta0 = %.3f deg (positive sequence: %d)\n',theta0,dqInfo.positiveSequence);
sweepOpts=opts; sweepOpts.verbose=false; sweepOpts.csvFile='mec_torque_sweep.csv';
sweepOpts.gapBCsvFile='mec_gapB_sweep.csv'; sweepOpts.gapBins=360;
angles=0:1:18;
write_femm_operating_point('femm_operating_point.lua',drive,theta0,angles, ...
    mec.network.airgapRadius_m,mec.network.sectorRepeatCount);
sweep=run_mec_angle_sweep(mec,angles,drive,sweepOpts);
fprintf('Sweep: mean torque %.6g N.m, ripple (p-p) %.6g N.m, %d/%d points converged\n', ...
    mean(sweep.torqueNm),max(sweep.torqueNm)-min(sweep.torqueNm),sum(sweep.converged),numel(angles));
figure('Name','MEC current-controlled torque vs rotor position');
plot(sweep.rotorAngle_deg,sweep.torqueNm,'b-o','LineWidth',1.3); grid on;
xlabel('Mechanical rotor angle (deg)'); ylabel('Full-machine torque (N m)');
title(sprintf('Mesh-based MEC: id=0 A, iq=5 A (peak), p=10, N=%g',turnsPerCoilSide));

gapCmp=[]; torqueCmp=[];
if exist('femm_reference_gapB.csv','file')==2
    gapCmp=compare_mec_femm_gapB('mec_gapB_sweep.csv','femm_reference_gapB.csv', ...
        angles(1),mec.model.stackLength,mec.network.airgapRadius_m);
end
if exist('femm_reference_torque.csv','file')==2
    torqueCmp=compare_mec_femm_sweep('mec_torque_sweep.csv','femm_reference_torque.csv');
end
try
    save(fullfile(here,'three_phase_mec_results.mat'),'mec','baseExc','solBase','baseCmp', ...
        'exc','solLoad','sweep','drive','gapCmp','torqueCmp','theta0','dqInfo');
catch saveErr
    % Octave cannot save the containers.Map inside mec; keep the results.
    warning('Saving mec failed (%s); saving results without it.',saveErr.message);
    save(fullfile(here,'three_phase_mec_results.mat'),'baseExc','baseCmp','exc','sweep','drive', ...
        'gapCmp','torqueCmp','theta0','dqInfo');
end
disp('Three-phase MEC test completed. Run femm_reference_sweep.lua in FEMM (it reads femm_operating_point.lua), then re-run this script to compare.');

