function sol = solve_mesh_mec(mec, opts)
%SOLVE_MESH_MEC Nonlinear dual-mesh magnetic circuit solver.
%   sol = solve_mesh_mec(mec)
%   sol = solve_mesh_mec(mec,opts)
%
% Kirchhoff flux balance A*phi = 0 with branch law phi = (A'*V + F)./R.
% R uses series half paths (mec_branch_reluctance). F = PM MMF + winding MMF.
%
% Nonlinear iron (opts.nonlinearMethod):
%  'newton' (default): each iron cell is linearised at its current B as
%     B = mu0*mu_d*(H + Hc_eq*e),  e = B/|B|,  Hc_eq = |B|/(mu0*mu_d) - H(|B|)
%     i.e. differential permeability plus an equivalent remanence along B,
%     which enters the network exactly like a magnet. At convergence the
%     B-H law holds exactly in every cell. Adaptive damping of the B update.
%     Warm start with opts.initialCellBown_T (cell B in each cell's own frame).
%  'picard': secant-permeability fixed point relaxed in log(mu), adaptive
%     relaxation, warm start with opts.initialCellMuR. It can stall in
%     deeply saturated corners (update gain 1-mu_secant/mu_diff).
% B-H tables are extended past their last point with slope mu0.
%
% Cell flux density: each triangle's three outward edge fluxes (several
% sliding links on one ring edge are summed, unpaired boundary edges carry
% zero flux) give B by an edge-length-weighted fit. Because the edge
% fluxes balance exactly, this recovers the constant B of the lowest-order
% (Raviart-Thomas) face element exactly. Rotor-cell B is rotated into the
% global frame.
%
% Torque: Arkkio's area-weighted Maxwell stress over the stator-side Airgap
% annulus, T = rep*L/(mu0*(ro-ri)) * sum(r*Br*Bt*dS).
%
% Flux linkage: A_z in the stator is recovered as the stream function of
% the branch fluxes (A = 0 at the outer stator boundary, like FEMM).
% Circuit linkage = sum over coil regions of turns*L*mean(A), per FEMM's
% definition, for the modelled sector.

if nargin<2 || isempty(opts)
    if isfield(mec,'options'), opts=mec.options; else, opts=struct(); end
end
if ~isfield(mec,'network') || ~isfield(mec,'mesh')
    error('Input must be returned by extract_mesh_mec.');
end
N=mec.network; M=N.cellCount; E=N.branchCount;
if ~N.connected
    error('MEC:DisconnectedNetwork','Dual MEC graph is disconnected. Verify sliding-interface pairing.');
end
mu0=N.mu0;
maxIt=80; tol=2e-4; relax=0.5; verbose=true; doTorque=true; bins=720;
if isfield(opts,'maxNonlinearIterations'), maxIt=opts.maxNonlinearIterations; end
if isfield(opts,'nonlinearTolerance'), tol=opts.nonlinearTolerance; end
if isfield(opts,'permeabilityRelaxation'), relax=opts.permeabilityRelaxation; end
if isfield(opts,'verbose'), verbose=opts.verbose; end
if isfield(opts,'computeTorque'), doTorque=opts.computeTorque; end
if isfield(opts,'torqueBins'), bins=opts.torqueBins; end
dualPoint='circumcenter';
if isfield(N,'dualPoint'), dualPoint=N.dualPoint; end
relaxMax=min(0.9,max(relax,0.5));

muCell=N.cellMuRInitial(:);
if isfield(opts,'initialCellMuR') && numel(opts.initialCellMuR)==M
    muCell=opts.initialCellMuR(:);
end
Fw=get_net_field(N,'branchMMF_winding_At',zeros(E,1));
Fw=Fw(:);

% Group nonlinear cells by material so the B-H update is vectorised.
nlGroups=build_bh_groups(N);
nl=false(M,1);
for k=1:numel(nlGroups), nl(nlGroups(k).cells)=true; end
method='newton';
if isfield(opts,'nonlinearMethod') && ~isempty(opts.nonlinearMethod), method=lower(opts.nonlinearMethod); end
ab=N.branchCells;

resHist=nan(maxIt,1); converged=false; prevDelta=inf; it=0;
HcEq=zeros(M,1); eOwn=zeros(M,2);
if strcmp(method,'picard')
    for it=1:maxIt
        [R,Fpm]=mec_branch_reluctance(N,muCell,mu0,dualPoint);
        [V,phi]=solve_linear_network(N.incidence,1./R,Fpm+Fw,M);
        [Bxy,Bown]=reconstruct_cell_B(N,phi,mec.model.stackLength);
        Bnew=sqrt(sum(Bxy.^2,2));
        if ~any(nl), converged=true; break; end
        muNew=bh_secant(nlGroups,Bnew,muCell,mu0);
        delta=norm(muNew(nl)-muCell(nl))/max(norm(muCell(nl)),1e-12);
        resHist(it)=delta;
        if verbose, fprintf('MEC Picard iteration %2d: relative mu change = %.4g (relax %.2f)\n',it,delta,relax); end
        if delta<tol, converged=true; break; end
        if delta>1.02*prevDelta, relax=max(0.08,0.6*relax); else, relax=min(relaxMax,1.15*relax); end
        prevDelta=delta;
        lm=log(muCell(nl)); muCell(nl)=exp(lm+relax*(log(muNew(nl))-lm));
    end
    muNet=muCell;
else
    % Initial state: warm start or one secant solve.
    if isfield(opts,'initialCellBown_T') && isequal(size(opts.initialCellBown_T),[M 2])
        Bbar=opts.initialCellBown_T;
    else
        [R,Fpm]=mec_branch_reluctance(N,muCell,mu0,dualPoint);
        [V,phi]=solve_linear_network(N.incidence,1./R,Fpm+Fw,M);
        [~,Bbar]=reconstruct_cell_B(N,phi,mec.model.stackLength);
    end
    alpha=1; muNet=muCell;
    for it=1:maxIt
        bm=sqrt(sum(Bbar.^2,2));
        [Hm,mud]=bh_eval(nlGroups,bm,mu0);
        muNet=muCell; muNet(nl)=mud(nl);
        HcEq=zeros(M,1); eOwn=zeros(M,2);
        ok=nl & bm>1e-9;
        HcEq(ok)=bm(ok)./(mu0*mud(ok))-Hm(ok);
        eOwn(ok,:)=Bbar(ok,:)./[bm(ok) bm(ok)];
        [R,Fpm,hAe,hBe]=mec_branch_reluctance(N,muNet,mu0,dualPoint);
        Feq=equivalent_remanence_mmf(ab,HcEq,eOwn,N,hAe,hBe);
        [V,phi]=solve_linear_network(N.incidence,1./R,Fpm+Fw+Feq,M);
        [Bxy,Bown]=reconstruct_cell_B(N,phi,mec.model.stackLength);
        if ~any(nl), converged=true; break; end
        dB=Bown(nl,:)-Bbar(nl,:);
        delta=norm(dB(:))/max(norm(reshape(Bbar(nl,:),[],1)),1e-12);
        resHist(it)=delta;
        if verbose, fprintf('MEC Newton iteration %2d: relative B change = %.4g (damping %.2f)\n',it,delta,alpha); end
        if delta<tol, converged=true; break; end
        if delta>prevDelta, alpha=max(0.1,0.5*alpha); else, alpha=min(1,1.5*alpha); end
        prevDelta=delta;
        Bbar=Bbar+alpha*(Bown-Bbar);
    end
end
% Final linear solution of the converged linearisation.
[R,Fpm,hAe,hBe]=mec_branch_reluctance(N,muNet,mu0,dualPoint);
Feq=equivalent_remanence_mmf(ab,HcEq,eOwn,N,hAe,hBe);
F=Fpm+Fw+Feq;
[V,phi]=solve_linear_network(N.incidence,1./R,F,M);
[Bxy,Bown]=reconstruct_cell_B(N,phi,mec.model.stackLength);
Bmag=sqrt(sum(Bxy.^2,2));
% Report physical (secant) permeability and reluctance.
muCell=bh_secant(nlGroups,Bmag,muNet,mu0);
[R,~,~,~,useC]=mec_branch_reluctance(N,muCell,mu0,dualPoint);
g=1./R;
kclResidual=norm(N.incidence*phi)/max(norm(phi),1e-30);

branchB=phi./N.branchArea_m2(:);
if doTorque && isfinite(N.airgapRadius_m) && any(N.torqueAirgapCellMask)
    [torque,torqueData]=airgap_arkkio_torque(mec,Bxy,bins,mu0);
else
    torque=NaN;
    torqueData=struct('available',false,'reason','No Airgap block label found or torque disabled.');
end

% Stator A_z and flux linkage.
[Anode,psiCirc]=stator_flux_linkage(mec,N,phi);

% Quadratic network energy (linear-equivalent; not the nonlinear co-energy,
% do not use for virtual-work torque).
energy=0.5*sum(phi.^2.*R);
sol=struct('converged',converged,'iterations',it,'muRelativeChangeHistory',resHist(1:it), ...
    'cellPotential_A',V,'branchFlux_Wb',phi,'branchFluxDensity_T',branchB, ...
    'branchMMF_total_At',F,'branchMMF_ironEquivalent_At',Feq, ...
    'branchMMF_PM_At',Fpm, ...
    'branchMMF_winding_At',Fw, ...
    'branchUsesCircumcentre',useC, ...
    'cellBxy_T',Bxy,'cellBown_T',Bown,'cellBmag_T',Bmag,'cellMuR',muCell, ...
    'nonlinearMethod',method, ...
    'branchReluctance_Hinv',R,'branchPermeance_H',g, ...
    'airgapBranchPermeance_H',g(N.branchIsAirgapPath), ...
    'rotorIronPathReluctance_Hinv',R(N.branchIsRotorIronPath), ...
    'statorIronPathReluctance_Hinv',R(N.branchIsStatorIronPath), ...
    'kclRelativeResidual',kclResidual, ...
    'statorNodeAz_Wbpm',Anode,'fluxLinkageCircuit_Wb',psiCirc, ...
    'circuitNames',{mec.model.circuitOrder}, ...
    'magneticEnergy_J_estimate',energy,'torqueNm',torque, ...
    'torqueData',torqueData,'mesh',mec.mesh,'network',N);
if verbose
    fprintf('MEC solve complete: %d cells, %d branches, converged=%d, iterations=%d\n',M,E,converged,it);
    if isfinite(torque), fprintf('Air-gap Arkkio torque estimate: %.6g N.m\n',torque); end
end
end

function [V,phi]=solve_linear_network(A,g,F,N)
% A*phi=0, phi=g.*(A'*V+F). Potential of cell 1 fixed to zero.
L=A*spdiags(g,0,numel(g),numel(g))*A';
rhs=-A*(g.*F);
V=zeros(N,1);
if N>1
    V(2:end)=L(2:end,2:end)\rhs(2:end);
end
phi=g.*(A'*V+F);
end

function [Bxy,Bown]=reconstruct_cell_B(N,phi,depth)
M=N.cellCount;
fs=accumarray([N.branchSlotA(:);N.branchSlotB(:)],[phi(:);-phi(:)],[3*M 1]);
Phi=reshape(fs/depth,M,3);                    % outward flux per unit depth
len=reshape(N.slotLength_m,M,3);
nx=reshape(N.slotNormal(:,1),M,3); ny=reshape(N.slotNormal(:,2),M,3);
wx=len.*nx; wy=len.*ny;
Sxx=sum(wx.^2,2); Sxy=sum(wx.*wy,2); Syy=sum(wy.^2,2);
Sxb=sum(wx.*Phi,2); Syb=sum(wy.*Phi,2);
det=Sxx.*Syy-Sxy.^2;
Bx=(Syy.*Sxb-Sxy.*Syb)./det;
By=(Sxx.*Syb-Sxy.*Sxb)./det;
rot=get_net_field(N,'cellRotation_rad',zeros(M,1));
c=cos(rot); s=sin(rot);
Bxy=[c.*Bx-s.*By, s.*Bx+c.*By];
Bown=[Bx By];
end

function G=build_bh_groups(N)
G=struct('cells',{},'B',{},'H',{},'B1',{},'mu1',{},'Bend',{},'Hend',{});
M=N.cellCount; done=false(M,1);
has=cellfun(@(x) ~isempty(x) && size(x,1)>=2,N.cellBH);
mat=N.cellMaterialIndex(:);
for m=unique(mat(has)).'
    cells=find(has & mat==m & ~done);
    if isempty(cells), continue; end
    bh=sortrows(N.cellBH{cells(1)},1);
    [Bc,iu]=unique(bh(:,1)); Hc=bh(iu,2);
    pos=find(Bc>0 & Hc>0,1,'first');
    if isempty(pos), continue; end
    G(end+1)=struct('cells',cells,'B',Bc,'H',Hc,'B1',Bc(pos), ...
        'mu1',Bc(pos)/(N.mu0*Hc(pos)),'Bend',Bc(end),'Hend',Hc(end)); %#ok<AGROW>
    done(cells)=true;
end
end

function mu=bh_secant(G,B,mu,mu0)
for k=1:numel(G)
    c=G(k).cells; b=B(c); m=zeros(size(b));
    lo=b<=G(k).B1;
    hi=b>G(k).Bend;
    md=~lo & ~hi;
    m(lo)=G(k).mu1;
    if any(md)
        H=interp1(G(k).B,G(k).H,b(md),'linear');
        m(md)=b(md)./(mu0*H);
    end
    if any(hi)
        H=G(k).Hend+(b(hi)-G(k).Bend)/mu0;
        m(hi)=b(hi)./(mu0*H);
    end
    mu(c)=min(max(m,1),1e5);
end
end

function [H,mud]=bh_eval(G,B,mu0)
% H(|B|) and relative differential permeability dB/(mu0*dH) per cell.
H=zeros(size(B)); mud=ones(size(B));
for k=1:numel(G)
    c=G(k).cells; b=B(c); h=zeros(size(b)); md=ones(size(b));
    lo=b<=G(k).B1; hi=b>G(k).Bend; mid=~lo & ~hi;
    h(lo)=b(lo)/(mu0*G(k).mu1); md(lo)=G(k).mu1;
    if any(mid)
        Bt=G(k).B; Ht=G(k).H;
        j=interp1(Bt,(1:numel(Bt))',b(mid),'linear');
        j=min(max(floor(j),1),numel(Bt)-1);
        sl=(Bt(j+1)-Bt(j))./(Ht(j+1)-Ht(j));
        h(mid)=Ht(j)+(b(mid)-Bt(j))./sl;
        md(mid)=sl/mu0;
    end
    h(hi)=G(k).Hend+(b(hi)-G(k).Bend)/mu0; md(hi)=1;
    H(c)=h; mud(c)=max(md,1);
end
end

function F=equivalent_remanence_mmf(ab,HcEq,eOwn,N,hA,hB)
a=ab(:,1); b=ab(:,2);
if ~any(HcEq), F=zeros(size(a)); return; end
F=HcEq(a).*hA.*sum(eOwn(a,:).*N.branchNormalA,2) - HcEq(b).*hB.*sum(eOwn(b,:).*N.branchNormalB,2);
end
function [T,data]=airgap_arkkio_torque(mec,Bxy,nBins,mu0)
N=mec.network; mask=N.torqueAirgapCellMask(:);
xy=N.cellCentroids(mask,:); B=Bxy(mask,:); A=N.cellArea(mask);
r=sqrt(sum(xy.^2,2)); th=atan2(xy(:,2),xy(:,1));
Br=B(:,1).*cos(th)+B(:,2).*sin(th);
Bt=-B(:,1).*sin(th)+B(:,2).*cos(th);
ri=N.torqueAnnulusInnerRadius_m; ro=N.torqueAnnulusOuterRadius_m;
Ls=mec.model.stackLength; repeat=N.sectorRepeatCount; sector=N.sectorAngle_rad;
Tsector=Ls/(mu0*(ro-ri))*sum(r.*Br.*Bt.*A);
T=repeat*Tsector;
% Area-weighted angular profile of Br*Bt (diagnostic).
ib=floor(mod(th,sector)/sector*nBins)+1; ib=max(1,min(nBins,ib));
wsum=accumarray(ib,A,[nBins 1]);
val=accumarray(ib,A.*Br.*Bt,[nBins 1])./max(wsum,eps); val(wsum==0)=NaN;
centers=((1:nBins)'-0.5)*(sector/nBins);
data=struct('available',true,'radius_m',N.airgapRadius_m,'annulusInner_m',ri,'annulusOuter_m',ro, ...
    'meanRadiusOfSamples_m',sum(r.*A)/sum(A),'sampleCount',numel(r), ...
    'sectorAngle_rad',sector,'sectorRepeatCount',repeat, ...
    'angularBins',centers,'BrBtMean_T2',val, ...
    'integralBrBt_dtheta_T2',sum(r.*Br.*Bt.*A)/(N.airgapRadius_m^2*(ro-ri)), ...
    'torquePerSectorNm',Tsector,'torqueNm',T, ...
    'method','Arkkio area-weighted Maxwell stress over stator-side Airgap annulus, repeated periodic sector');
end

function [Anode,psi]=stator_flux_linkage(mec,N,phi)
nNode=size(mec.mesh.nodes,1);
Anode=nan(nNode,1);
nc=numel(mec.model.circuitOrder); psi=nan(nc,1);
if ~isfield(N,'statorA'), return; end
S=N.statorA; Ls=mec.model.stackLength;
loc=zeros(nNode,1); loc(S.nodes)=1:numel(S.nodes);
M=N.cellCount;
fs=accumarray([N.branchSlotA(:);N.branchSlotB(:)],[phi(:);-phi(:)],[3*M 1]);
m=numel(S.slots);
D=sparse([(1:m)';(1:m)'],[loc(S.n1);loc(S.n2)],[-ones(m,1);ones(m,1)],m,numel(S.nodes));
d=S.sign(:).*fs(S.slots)/Ls;
root=loc(S.rootNode); keepCol=true(numel(S.nodes),1); keepCol(root)=false;
Dk=D(:,keepCol);
Aloc=zeros(numel(S.nodes),1);
Aloc(keepCol)=(Dk'*Dk)\(Dk'*d);
Anode(S.nodes)=Aloc;
turnScale=get_net_field(N,'windingTurnsScale',1);
psi=zeros(nc,1);
tri=mec.mesh.triangles;
for q=1:numel(N.coilRegions)
    C=N.coilRegions(q);
    if isempty(C.cells), continue; end
    a=N.cellArea(C.cells);
    Am=mean(Anode(tri(C.cells,:)),2);
    psi(C.circuitIndex)=psi(C.circuitIndex)+C.turns*turnScale*Ls*sum(a.*Am)/sum(a);
end
end

function v=get_net_field(N,name,default)
if isfield(N,name), v=N.(name); else, v=default; end
end
