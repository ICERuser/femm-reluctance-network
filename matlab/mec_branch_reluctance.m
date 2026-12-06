function [R, F_pm, hA, hB, useC] = mec_branch_reluctance(X, muCell, mu0, dualPoint)
%MEC_BRANCH_RELUCTANCE Series half-path branch reluctance and matching PM MMF.
%   R    = (hA/muA + hB/muB + gap)/(mu0*area)
%   F_pm = HcA*hA*(mA.nA) - HcB*hB*(mB.nB)      (own-frame normals)
% X is a network struct (branchCells, branchHa_c_m, ...) or a branch set
% from extract_mesh_mec (cells, hAc, ...). F_pm needs network cell data.
%
% Half-path lengths hA, hB are chosen once from the geometry, independent
% of permeability, so the nonlinear iteration map stays continuous:
%   circumcentric (both hc > 0)                     -> hA=hAc, hB=hBc
%   one side negative, both cells linear materials   -> exact signed halves
%       (if the signed reluctance is well-posed)
%   one side negative otherwise                      -> centroid split
%       rescaled to the circumcentric total length (exact cot-weight
%       in a homogeneous region, always positive)
%   circumcentric total below minRatio*centroid total (nearly coincident
%       circumcentres, e.g. two right triangles; or a non-Delaunay edge)
%       -> centroid split scaled to minRatio*centroid total, i.e. the two
%       cells are almost merged, as the circumcentric dual implies
% minRatio = X.dualMinRatio if present, else 1e-3.
% With dualPoint='centroid' the centroid distances are always used.
if nargin<4 || isempty(dualPoint), dualPoint='circumcenter'; end
if isfield(X,'branchCells')
    a=X.branchCells(:,1); b=X.branchCells(:,2);
    hAc=X.branchHa_c_m; hBc=X.branchHb_c_m; hAg=X.branchHa_g_m; hBg=X.branchHb_g_m;
    gap=X.branchGap_m; area=X.branchArea_m2;
else
    a=X.cells(:,1); b=X.cells(:,2);
    hAc=X.hAc; hBc=X.hBc; hAg=X.hAg; hBg=X.hBg; gap=X.gap; area=X.area;
end
hA=hAg; hB=hBg; useC=false(size(hA));
if ~strcmpi(dualPoint,'centroid')
    minRatio=1e-3;
    if isfield(X,'dualMinRatio') && ~isempty(X.dualMinRatio), minRatio=X.dualMinRatio; end
    sg=hAg+hBg; sc=max(hAc+hBc,minRatio*sg);
    both=hAc>0 & hBc>0 & (hAc+hBc)>=minRatio*sg;
    other=~both;
    % Exact signed circumcentric halves where both cells are linear
    % (fixed permeability) and the signed reluctance stays well-posed.
    if isfield(X,'cellIsNonlinear') && isfield(X,'cellMuRBase')
        lin=~X.cellIsNonlinear(:); mb=X.cellMuRBase(:);
        okLin=other & lin(a) & lin(b) & (hAc+hBc)>=minRatio*sg;
        if any(okLin)
            Rs=hAc(okLin)./mb(a(okLin))+hBc(okLin)./mb(b(okLin));
            Rg0=hAg(okLin)./mb(a(okLin))+hBg(okLin)./mb(b(okLin));
            ix=find(okLin); good=Rs>=minRatio*Rg0;
            both(ix(good))=true; other(ix(good))=false;
        end
    end
    hA(both)=hAc(both); hB(both)=hBc(both);
    s=sc(other)./sg(other);
    hA(other)=s.*hAg(other); hB(other)=s.*hBg(other);
    useC=both;
end
muA=max(muCell(a),1e-6); muB=max(muCell(b),1e-6);
R=(hA./muA+hB./muB+gap)./(mu0*area);
F_pm=[];
if nargout>1
    if isfield(X,'cellHc_Apm')
        hc=X.cellHc_Apm(:); m=X.cellMagnetization;
        F_pm=hc(a).*hA.*sum(m(a,:).*X.branchNormalA,2) - hc(b).*hB.*sum(m(b,:).*X.branchNormalB,2);
    else
        F_pm=zeros(size(R));
    end
end
end
