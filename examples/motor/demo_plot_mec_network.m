% DEMO_PLOT_MEC_NETWORK Plot the MEC circuit of motor.fem in four views.
% Uses motor.fem and motor.ans in this folder and the library in ../../matlab.
% Saves PNG files next to the script (set savePlots=false to skip).
clear; clc;
% Make the MEC library and this example folder available.
here = fileparts(mfilename('fullpath'));
if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'matlab'));
cd(here);
savePlots = true;
opts = struct('verbose', false, 'maxNonlinearIterations', 80, 'nonlinearTolerance', 2e-4);
mec = extract_mesh_mec('motor.fem', 'motor.ans', opts);

% 1) Whole sector: mesh coloured by material, branches as a fine web.
plot_mec_network(mec, [], struct('showNodes', false, 'lineWidth', 0.1));
if savePlots, print('-dpng', '-r200', 'mec_network_overview.png'); end

% 2) Tooth tip / slot opening / air gap / magnet edge.
plot_mec_network(mec, [], struct('box', [52.6 56.2 14.0 17.6]));
if savePlots, print('-dpng', '-r200', 'mec_network_toothtip.png'); end

% 3) Sliding interface at half a ring pitch: each rotor cell links to two stator cells.
[m1, ~] = prepare_mec_operating_point(mec, struct('rotorAngle_deg', 0.04));
plot_mec_network(m1, [], struct('box', [54.55 55.25 15.55 16.25], 'lineWidth', 0.8));
if savePlots, print('-dpng', '-r200', 'mec_network_gaplinks.png'); end

% 4) Loaded operating point, branches coloured by flux density.
cmd = struct('rotorAngle_deg', 0, 'id_A', 0, 'iq_A', 5, 'theta0_deg', 'auto', 'windingTurnsScale', 100);
[m2, ~] = prepare_mec_operating_point(mec, cmd);
s2 = solve_mesh_mec(m2, opts);
plot_mec_network(m2, s2, struct('box', [50 64 8 22], 'colorBy', 'flux', ...
    'fluxLimits', [0 2], 'showNodes', false, 'showMesh', false, 'lineWidth', 0.5, ...
    'title', 'Branch flux density, iq = 5 A x 100 turns, rotor 0 deg'));
if savePlots, print('-dpng', '-r200', 'mec_network_flux.png'); end
