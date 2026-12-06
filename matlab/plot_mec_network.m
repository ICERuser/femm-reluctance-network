function h = plot_mec_network(mec, sol, opts)
%PLOT_MEC_NETWORK Plot the mesh-derived magnetic equivalent circuit.
%   plot_mec_network(mec)            network at rotor angle 0, whole model
%   plot_mec_network(mecOp)          network at an operating point from
%                                    prepare_mec_operating_point (rotated rotor,
%                                    rebuilt gap links)
%   plot_mec_network(mecOp, sol)     same, with the solution from solve_mesh_mec
%   plot_mec_network(mecOp, sol, opts)
%   h = plot_mec_network(...)        handles of the plotted objects
%
% What is drawn
%   nodes     one per FEMM triangle, at its circumcentre (or centroid)
%   branches  one per shared triangle edge (cell-to-cell reluctance)
%   periodic  links across the 0/180-degree sector cut (drawn at the
%             neighbouring image position)
%   gap links rotor-to-stator links across FEMM's periodic air gap
%   mesh      FEMM triangles, filled by material (optional)
%
% opts fields (all optional)
%   box         [xmin xmax ymin ymax] in mm. Default: whole model. Use a box
%               to see individual branches, e.g. [52.6 56.2 14 17.6].
%   colorBy     'type' (default) or 'flux': colour branches by flux density
%               |phi|/area (needs sol)
%   fluxLimits  [Bmin Bmax] colour limits for 'flux' (default [0 max])
%   showMesh    true/false (default true)
%   showNodes   true/false/'auto' (default 'auto': only if <= 4000 nodes in box)
%   dualPoint   'circumcenter' (default) or 'centroid'
%   lineWidth   branch line width (default: chosen from the number of branches)
%   ax          axes to draw into (default: new figure)
%   title       plot title (default: automatic)
%
% Examples
%   mec = extract_mesh_mec('motor.fem','motor.ans');
%   plot_mec_network(mec);                                     % overview
%   plot_mec_network(mec, [], struct('box',[54.55 55.25 15.55 16.25]));
%   [m,~] = prepare_mec_operating_point(mec, struct('rotorAngle_deg',0.04));
%   s = solve_mesh_mec(m);
%   plot_mec_network(m, s, struct('box',[53.4 55.9 14.6 17.1],'colorBy','flux'));

if nargin < 2, sol = []; end
if nargin < 3 || isempty(opts), opts = struct(); end
N = mec.network;
mesh = mec.mesh;
scale = 1e3;                                   % m -> mm

bx        = getopt(opts, 'box', []);
colorBy   = lower(getopt(opts, 'colorBy', 'type'));
showMesh  = getopt(opts, 'showMesh', true);
showNodes = getopt(opts, 'showNodes', 'auto');
dualPoint = lower(getopt(opts, 'dualPoint', 'circumcenter'));
if strcmp(colorBy, 'flux') && isempty(sol)
    error('colorBy=''flux'' needs the solution struct from solve_mesh_mec.');
end

% ---- Node positions at the current rotor angle.
rotAng = zeros(N.cellCount, 1);
if isfield(N, 'cellRotation_rad'), rotAng = N.cellRotation_rad(:); end
if strcmp(dualPoint, 'centroid') || ~isfield(N, 'cellCircumcenters')
    P0 = N.cellCentroids;
else
    P0 = N.cellCircumcenters;
end
P = rotate_rows(P0, rotAng) * scale;

% ---- Branch end points (stator end of a link rotated next to its rotor end).
a = N.branchCells(:, 1); b = N.branchCells(:, 2);
pa = P(a, :); pb = P(b, :);
if isfield(N, 'branchShiftB')
    sh = N.branchShiftB(:);
    k = sh ~= 0;
    if any(k)
        pb(k, :) = rotate_rows(pb(k, :), sh(k) * N.sectorAngle_rad);
    end
end
isPer = logical(N.branchIsPeriodic(:));
isGap = logical(N.branchIsSlidingInterface(:));
isOrd = ~isPer & ~isGap;

% ---- Region selection.
if isempty(bx)
    allP = mesh.nodes * scale;
    bx = [min(allP(:, 1)) max(allP(:, 1)) min(allP(:, 2)) max(allP(:, 2))];
    bx = bx + [-1 1 -1 1] * 0.02 * max(bx(2) - bx(1), bx(4) - bx(3));
end
inBox = @(q) q(:, 1) >= bx(1) & q(:, 1) <= bx(2) & q(:, 2) >= bx(3) & q(:, 2) <= bx(4);
selB = inBox(pa) | inBox(pb);
selN = inBox(P);
nB = sum(selB);
lw = getopt(opts, 'lineWidth', max(0.1, min(1.0, 300 / sqrt(max(nB, 1)) / 10)));

% ---- Axes.
ax = getopt(opts, 'ax', []);
if isempty(ax)
    figure('Name', 'MEC network', 'Color', 'w');
    ax = gca;
end
hold(ax, 'on');
h = struct();

% ---- Mesh, filled by material group.
[groupNames, groupColors, cellGroup] = material_groups(N);
if showMesh
    tri = mesh.triangles;
    V = mesh.nodes * scale;
    nodeRot = zeros(size(V, 1), 1);
    rotorTri = rotAng ~= 0;
    if any(rotorTri)
        rn = unique(tri(rotorTri, :));
        nodeRot(rn) = rotAng(find(rotorTri, 1));
        V = rotate_rows(V, nodeRot);
    end
    triSel = selN | inBox(N.cellCentroids * scale);
    if ~all(triSel)
        pad = 0.15 * max(bx(2) - bx(1), bx(4) - bx(3));
        bigBox = bx + [-pad pad -pad pad];
        triSel = inBox_any(V, tri, bigBox);
    end
    C = 0.6 * groupColors(cellGroup(triSel), :) + 0.4;   % lightened
    edgeCol = [0.6 0.6 0.6];
    if sum(triSel) > 20000, edgeCol = 'none'; end
    h.mesh = patch(ax, 'Faces', tri(triSel, :), 'Vertices', V, ...
        'FaceVertexCData', C, 'FaceColor', 'flat', 'EdgeColor', edgeCol, 'LineWidth', 0.25);
end

% ---- Branches.
switch colorBy
    case 'flux'
        Bn = abs(sol.branchFlux_Wb(:)) ./ N.branchArea_m2(:);
        lim = getopt(opts, 'fluxLimits', [0 max(Bn(selB))]);
        if lim(2) <= lim(1), lim(2) = lim(1) + eps; end
        cmap = flux_colormap(64);
        idx = 1 + round((min(max(Bn, lim(1)), lim(2)) - lim(1)) / (lim(2) - lim(1)) * 63);
        h.branches = gobjects_compat(64);
        for c = 1:64
            s = selB & idx == c;
            if any(s)
                h.branches(c) = draw_segments(ax, pa(s, :), pb(s, :), cmap(c, :), lw);
            end
        end
        colormap(ax, cmap); caxis(ax, lim);
        cb = colorbar(ax); ylabel(cb, '|branch flux| / area (T)');
    otherwise
        h.branches = draw_segments(ax, pa(selB & isOrd, :), pb(selB & isOrd, :), [0 0 0], lw);
        if any(selB & isPer)
            h.periodic = draw_segments(ax, pa(selB & isPer, :), pb(selB & isPer, :), [0.13 0.47 0.71], 1.6 * lw);
        end
        if any(selB & isGap)
            h.gapLinks = draw_segments(ax, pa(selB & isGap, :), pb(selB & isGap, :), [0.84 0.15 0.16], 1.6 * lw);
        end
end

% ---- Nodes.
if ischar(showNodes), showNodes = sum(selN) <= 4000; end
if showNodes && any(selN)
    ms = max(2, min(6, 60 / sqrt(sum(selN))));
    h.nodes = scatter(ax, P(selN, 1), P(selN, 2), ms^2, groupColors(cellGroup(selN), :), ...
        'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.2);
end

axis(ax, 'equal');
xlim(ax, bx(1:2)); ylim(ax, bx(3:4));
xlabel(ax, 'x (mm)'); ylabel(ax, 'y (mm)');
box(ax, 'on');
rotDeg = 0; if isfield(N, 'rotorAngle_deg'), rotDeg = N.rotorAngle_deg; end
ttl = getopt(opts, 'title', {sprintf('MEC network, rotor %.3g deg', rotDeg), ...
    sprintf('%d of %d nodes, %d of %d branches shown', sum(selN), N.cellCount, nB, N.branchCount)});
title(ax, ttl, 'FontWeight', 'normal');

% ---- Legend (proxy objects so the legend is independent of what is visible).
lh = []; lt = {};
if ~strcmp(colorBy, 'flux')
    lh(end + 1) = plot(ax, NaN, NaN, '-', 'Color', [0 0 0], 'LineWidth', 1); lt{end + 1} = 'branch';
    lh(end + 1) = plot(ax, NaN, NaN, '-', 'Color', [0.13 0.47 0.71], 'LineWidth', 1.5); lt{end + 1} = 'periodic link';
    lh(end + 1) = plot(ax, NaN, NaN, '-', 'Color', [0.84 0.15 0.16], 'LineWidth', 1.5); lt{end + 1} = 'gap link';
end
showMat = showMesh || showNodes;
for g = 1:numel(groupNames)
    if showMat && any(cellGroup(selN) == g)
        lh(end + 1) = plot(ax, NaN, NaN, 's', 'MarkerFaceColor', groupColors(g, :), ...
            'MarkerEdgeColor', 'k', 'MarkerSize', 6, 'LineStyle', 'none'); %#ok<AGROW>
        lt{end + 1} = groupNames{g}; %#ok<AGROW>
    end
end
if ~isempty(lh), h.legend = legend(ax, lh, lt, 'Location', 'northeastoutside'); end
hold(ax, 'off');
end

% =====================================================================
function v = getopt(s, name, d)
if isfield(s, name) && ~isempty(s.(name)), v = s.(name); else, v = d; end
end

function Q = rotate_rows(Pm, ang)
ang = ang(:);
if isscalar(ang), ang = repmat(ang, size(Pm, 1), 1); end
c = cos(ang); s = sin(ang);
Q = [c .* Pm(:, 1) - s .* Pm(:, 2), s .* Pm(:, 1) + c .* Pm(:, 2)];
end

function hl = draw_segments(ax, p1, p2, col, lw)
% All segments as one line object, separated by NaN (fast in MATLAB and Octave).
n = size(p1, 1);
X = [p1(:, 1) p2(:, 1) nan(n, 1)].';
Y = [p1(:, 2) p2(:, 2) nan(n, 1)].';
hl = plot(ax, X(:), Y(:), '-', 'Color', col, 'LineWidth', lw);
end

function sel = inBox_any(V, tri, bx)
x = reshape(V(tri, 1), [], 3); y = reshape(V(tri, 2), [], 3);
sel = any(x >= bx(1) & x <= bx(2) & y >= bx(3) & y <= bx(4), 2);
end

function [names, colors, g] = material_groups(N)
names = {'Rotor iron', 'Magnet', 'Air gap', 'Stator iron', 'Coil', 'Air'};
colors = [0.55 0.55 0.55; 0.84 0.15 0.16; 0.62 0.79 0.88; ...
          0.39 0.39 0.39; 0.90 0.66 0.09; 0.78 0.86 0.94];
mn = N.cellMaterialName(:);
g = 6 * ones(numel(mn), 1);
for k = 1:numel(mn)
    s = mn{k};
    if ~isempty(strfind(s, 'Magnet')), g(k) = 2;            %#ok<STREMP>
    elseif ~isempty(regexpi(s, 'rotor', 'once')), g(k) = 1;
    elseif ~isempty(regexpi(s, 'stator', 'once')), g(k) = 4;
    elseif strncmp(s, 'Js', 2), g(k) = 5;
    elseif strcmpi(s, 'Airgap'), g(k) = 3;
    end
end
end

function cmap = flux_colormap(n)
% Light-to-dark map (pale orange -> red -> purple -> black), visible on white.
k = [0.99 0.88 0.55; 0.99 0.70 0.25; 0.94 0.40 0.15; 0.70 0.10 0.30; 0.35 0.03 0.40; 0 0 0];
t = linspace(0, 1, size(k, 1));
cmap = [interp1(t, k(:, 1), linspace(0, 1, n))', interp1(t, k(:, 2), linspace(0, 1, n))', ...
        interp1(t, k(:, 3), linspace(0, 1, n))'];
end

function g = gobjects_compat(n)
if exist('gobjects', 'builtin') || exist('gobjects', 'file')
    g = gobjects(n, 1);
else
    g = zeros(n, 1);
end
end
