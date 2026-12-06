function [mecOp, report] = prepare_mec_operating_point(mec, cmd)
%PREPARE_MEC_OPERATING_POINT Apply rotor position and three-phase excitation.
%
% cmd.rotorAngle_deg       mechanical rotor position, positive CCW (default 0)
% cmd.circuitCurrents_A    vector in FEMM circuit order (direct current mode)
% cmd.phaseCurrents_A      [Ia Ib Ic] peak instantaneous phase currents
% cmd.id_A, cmd.iq_A       rotor-frame current references (peak, amplitude invariant)
% cmd.polePairs            pole-pair count (default 10 for this model)
% cmd.theta0_deg           electrical offset of the rotor d-axis from phase A's
%                          axis. Number, or 'auto' (default) to compute it
%                          from the winding layout and magnet polarity
%                          (mec_dq_theta0)
% cmd.phaseCircuitNames    names for A,B,C (default {'Circs0','Circs1','Circs2'})
% cmd.windingTurnsScale    turns per FEMM block-label turn (default 1). The
%                          FEMM model has 1 turn per coil side; set this to
%                          the real turn count, and scale FEMM currents the same.
%
% Rotor rotation: all rotor-side cells rotate rigidly by the rotor angle.
% Cells are never wrapped back into the sector, so every rotor branch
% (ordinary and periodic) keeps its zero-angle geometry and PM source. The
% PM MMF uses each cell's own-frame normals, so it does not depend on the
% rotor angle. Only the sliding-interface links are rebuilt, with the
% sector periodicity handled through each link's shiftB rotation count.
%
% Winding sources: area-weighted sub-filaments with periodic image copies
% (mec_winding_mmf), so Ampere's law holds on every loop, including loops
% that go once around the sector.

if nargin < 2 || isempty(cmd), cmd = struct(); end
if ~isstruct(mec) || ~isfield(mec, 'network') || ~isfield(mec, 'model') || ~isfield(mec, 'mesh')
    error('Input mec must be a struct with network, model, and mesh fields.');
end
N0 = mec.network;
model = mec.model;
if ~isfield(N0,'ring') || ~isfield(N0.ring,'available') || ~N0.ring.available
    error('The MEC has no sliding-interface ring data. Re-run the corrected extract_mesh_mec.');
end

rotDeg = getopt(cmd, 'rotorAngle_deg', 0);
phi = rotDeg * pi / 180;
turnScale = getopt(cmd, 'windingTurnsScale', 1);
phaseNames = getopt(cmd, 'phaseCircuitNames', {'Circs0', 'Circs1', 'Circs2'});
pp = getopt(cmd, 'polePairs', 10);
nC = numel(model.circuitOrder);
theta0 = NaN; dqInfo = struct();

if isfield(cmd, 'circuitCurrents_A') && ~isempty(cmd.circuitCurrents_A)
    Icir = cmd.circuitCurrents_A(:);
    if numel(Icir) ~= nC
        error('circuitCurrents_A must have %d values in FEMM circuit order.', nC);
    end
    Iabc = map_circuits_to_abc(Icir, phaseNames, model.circuitOrder);
elseif isfield(cmd, 'phaseCurrents_A') && ~isempty(cmd.phaseCurrents_A)
    Iabc = cmd.phaseCurrents_A(:);
    if numel(Iabc) ~= 3, error('phaseCurrents_A must be [Ia Ib Ic].'); end
    Icir = map_abc_to_circuits(Iabc, phaseNames, model.circuitOrder, nC);
elseif isfield(cmd, 'id_A') || isfield(cmd, 'iq_A')
    id = getopt(cmd, 'id_A', 0);
    iq = getopt(cmd, 'iq_A', 0);
    theta0 = getopt(cmd, 'theta0_deg', 'auto');
    if ischar(theta0)
        [theta0, dqInfo] = mec_dq_theta0(mec, phaseNames, pp);
    end
    thetaE = pp * rotDeg + theta0;
    Iabc = [id * cosd(thetaE) - iq * sind(thetaE); ...
            id * cosd(thetaE - 120) - iq * sind(thetaE - 120); ...
            id * cosd(thetaE + 120) - iq * sind(thetaE + 120)];
    Icir = map_abc_to_circuits(Iabc, phaseNames, model.circuitOrder, nC);
else
    Icir = zeros(nC, 1);
    Iabc = zeros(3, 1);
end

% ---- Rigid rotor rotation (no wrapping).
rotorMask = N0.cellIsRotorSide(:);
cellRot = phi * double(rotorMask);
cellXY = N0.cellCentroids;
if any(rotorMask)
    cellXY(rotorMask, :) = rotate_xy(cellXY(rotorMask, :), phi);
end

% ---- Keep every non-sliding branch unchanged; rebuild the sliding links.
keep = ~N0.branchIsSlidingInterface(:);
SL = mec_build_sliding_links(N0.ring, phi, model.stackLength);
a = [N0.branchCells(keep, 1); SL.cells(:, 1)];
b = [N0.branchCells(keep, 2); SL.cells(:, 2)];
E = numel(a);

N = N0;
N.branchCount = E;
N.branchCells = [a b];
N.branchSlotA = [N0.branchSlotA(keep); SL.slotA];
N.branchSlotB = [N0.branchSlotB(keep); SL.slotB];
N.branchHa_c_m = [N0.branchHa_c_m(keep); SL.hAc];
N.branchHb_c_m = [N0.branchHb_c_m(keep); SL.hBc];
N.branchHa_g_m = [N0.branchHa_g_m(keep); SL.hAg];
N.branchHb_g_m = [N0.branchHb_g_m(keep); SL.hBg];
N.branchGap_m = [N0.branchGap_m(keep); SL.gap];
N.branchArea_m2 = [N0.branchArea_m2(keep); SL.area];
N.branchNormalA = [N0.branchNormalA(keep, :); SL.normalA];
N.branchNormalB = [N0.branchNormalB(keep, :); SL.normalB];
N.branchNormal = N.branchNormalA;
N.branchShiftB = [N0.branchShiftB(keep); SL.shiftB];
N.branchIsPeriodic = [N0.branchIsPeriodic(keep); SL.isPeriodic];
N.branchIsSlidingInterface = [false(sum(keep), 1); SL.isSliding];
if isfield(N0, 'branchIsGapTangential')
    N.branchIsGapTangential = [N0.branchIsGapTangential(keep); false(numel(SL.gap), 1)];
end
N.branchEdgeNodes = [N0.branchEdgeNodes(keep, :); SL.edgeNodes];
N.branchLength_m = N.branchHa_g_m + N.branchHb_g_m + N.branchGap_m;
N.branchMMF_PM_c_At = [N0.branchMMF_PM_c_At(keep); zeros(numel(SL.gap), 1)];
N.branchMMF_PM_g_At = [N0.branchMMF_PM_g_At(keep); zeros(numel(SL.gap), 1)];
N.incidence = sparse([a; b], [(1:E)'; (1:E)'], [ones(E, 1); -ones(E, 1)], N0.cellCount, E);
N.connected = true;
N.cellRotation_rad = cellRot;
N.cellCentroidsAtPosition = cellXY;
N.rotorAngle_deg = rotDeg;
N.rotorCellMask = rotorMask;
N.slidingInterfaceBranchCount = numel(SL.gap);


% ---- Winding sources.
Fcoil = mec_winding_mmf(N, cellXY, Icir, turnScale);
[R0, Fpm, ~, ~, useC] = mec_branch_reluctance(N, N.cellMuRInitial, N.mu0, N.dualPoint);
N.branchMMF_PM_only_At = Fpm;
N.branchMMF_winding_At = Fcoil;
N.branchMMF_PM_At = Fpm + Fcoil;   % total source (field name kept for compatibility)
N.circuitCurrents_A = Icir;
N.windingTurnsScale = turnScale;

N.branchIsPMPath = N.cellIsPM(a) | N.cellIsPM(b);
N.branchIsRotorIronPath = N.cellIsRotorIron(a) | N.cellIsRotorIron(b);
N.branchIsStatorIronPath = N.cellIsStatorIron(a) | N.cellIsStatorIron(b);
N.branchIsAirgapPath = N.branchIsSlidingInterface | N.cellIsAirgapOrAir(a) | N.cellIsAirgapOrAir(b);
N.branchAirgapIDs = find(N.branchIsAirgapPath);
N.branchRotorIronIDs = find(N.branchIsRotorIronPath);
N.branchStatorIronIDs = find(N.branchIsStatorIronPath);
N.branchPMIDs = find(N.branchIsPMPath);
N.branchReluctanceInitial_Hinv = R0;
N.branchPermeanceInitial_H = 1 ./ R0;
N.branchAirgapPermeanceInitial_H = N.branchPermeanceInitial_H(N.branchIsAirgapPath);
N.branchUsesCircumcentre = useC;
mdir = N0.cellMagnetization;
mdir(rotorMask, :) = rotate_xy(mdir(rotorMask, :), phi);
N.cellMagnetizationAtPosition = mdir;
kind = repmat({'dual'}, E, 1);
kind(N.branchIsPeriodic) = {'periodic_sector_link'};
kind(N.branchIsSlidingInterface) = {'sliding_airgap_coupling'};
N.branchKind = kind;

mecOp = mec;
mecOp.network = N;

windingLabels = [N.coilRegions.label];
active = false(size(windingLabels));
for q = 1:numel(N.coilRegions)
    ci = N.coilRegions(q).circuitIndex;
    active(q) = ci >= 1 && ci <= nC && abs(Icir(ci)) > 0;
end
report = struct( ...
    'rotorAngle_deg', rotDeg, ...
    'rotorAngle_rad', phi, ...
    'circuitNames', {model.circuitOrder}, ...
    'circuitCurrents_A', Icir, ...
    'phaseCurrents_A', Iabc(:).', ...
    'phaseCircuitNames', {phaseNames}, ...
    'theta0_deg', theta0, ...
    'dqAlignment', dqInfo, ...
    'windingLabelIndices', windingLabels(active), ...
    'windingSourceCount', sum(active), ...
    'windingTurnsScale', turnScale, ...
    'rotorCellCount', sum(rotorMask), ...
    'slidingInterfaceLinks', numel(SL.gap), ...
    'branchCount', E, ...
    'excitationDescription', 'PM MMF plus periodic-image filament winding sources');
end

function y = rotate_xy(x, ang)
if isempty(x), y = x; return; end
c = cos(ang); s = sin(ang);
y = [c * x(:, 1) - s * x(:, 2), s * x(:, 1) + c * x(:, 2)];
end

function v = getopt(s, name, default)
if isfield(s, name) && ~isempty(s.(name))
    v = s.(name);
else
    v = default;
end
end

function Icir = map_abc_to_circuits(Iabc, phaseNames, circuitOrder, nC)
Icir = zeros(nC, 1);
for k = 1:3
    ix = find(strcmp(circuitOrder, phaseNames{k}), 1);
    if isempty(ix)
        error('Phase circuit "%s" was not found in FEMM circuit list.', phaseNames{k});
    end
    Icir(ix) = Iabc(k);
end
end

function Iabc = map_circuits_to_abc(Icir, phaseNames, circuitOrder)
Iabc = zeros(3, 1);
for k = 1:3
    ix = find(strcmp(circuitOrder, phaseNames{k}), 1);
    if ~isempty(ix), Iabc(k) = Icir(ix); end
end
end
