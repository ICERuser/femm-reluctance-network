function c = mec_check_ampere(N, cellMask)
%MEC_CHECK_AMPERE Winding-source circulation around one sector loop.
% Builds a closed dual loop inside cellMask that goes once around the
% periodic sector (a path from a periodic-link cell at angle 0 to its partner
% at angle pi, closed by the periodic link), and returns the sum of the
% winding branch MMF around it. Ampere's law requires this to equal the net
% coil current enclosed, which is zero when each phase has its go and
% return sides in the sector.
F = N.branchMMF_winding_At(:);
a = N.branchCells(:,1); b = N.branchCells(:,2);
per = find(N.branchIsPeriodic & cellMask(a) & cellMask(b));
if isempty(per), c = NaN; return; end
e0 = per(1); s = a(e0); t = b(e0);
in = find(cellMask(a) & cellMask(b) & ~N.branchIsPeriodic & ~N.branchIsSlidingInterface);
M = N.cellCount;
adj = sparse([a(in); b(in)], [b(in); a(in)], [in; -in], M, M);
prevE = zeros(M,1); prevC = zeros(M,1); seen = false(M,1); seen(s) = true; q = s;
while ~isempty(q) && ~seen(t)
    nq = [];
    for u = q.'
        [v, ~, eid] = find(adj(:,u));
        for k = 1:numel(v)
            if ~seen(v(k))
                seen(v(k)) = true; prevC(v(k)) = u; prevE(v(k)) = eid(k); nq(end+1) = v(k); %#ok<AGROW>
            end
        end
    end
    q = nq(:);
end
if ~seen(t), c = NaN; return; end
c = 0; v = t;
while v ~= s
    e = prevE(v); u = prevC(v);
    % adj(v,u)=+e means branch e runs v->u; we traverse u->v.
    if e > 0, c = c - F(e); else, c = c + F(-e); end
    v = u;
end
c = c - F(e0);   % close t -> s through the periodic link (branch s -> t)
end
