function mec = extract_mesh_mec(femFile, ansFile, opts)
%EXTRACT_MESH_MEC Build a mesh-derived dual reluctance network from FEMM.
%   mec = extract_mesh_mec('motor.fem','motor.ans')
%   mec = extract_mesh_mec('motor.fem','motor.ans',opts)
%
% Network definition (finite-volume magnetic scalar potential):
%   * one magnetic-potential unknown per FEMM triangle;
%   * one flux branch per shared triangle edge, plus explicit periodic-cut
%     links and rotor/stator sliding-interface links;
%   * each branch is two half paths in series, one in each cell:
%       R = (hA/muA + hB/muB + gap)/(mu0*|e|*depth)
%     hA, hB are the perpendicular distances from each cell's dual point to
%     the shared edge (unequal halves are handled exactly);
%   * dual point = circumcentre by default. On the FEMM triangle mesh this is
%     the discrete-exterior-calculus dual of FEMM's own P1 A_z formulation,
%     with h = |e|*cot(opposite angle)/2. Branches whose circumcentric
%     reluctance would be non-positive or degenerate (non-Delaunay edges,
%     obtuse boundary triangles) fall back to centroid distances in the
%     solver. opts.dualPoint='centroid' reproduces a pure centroid scheme;
%   * permanent magnets: B = mu0*mur*(H + Hc*m) gives a branch MMF
%       Fpm = HcA*hA*(mA.nA) - HcB*hB*(mB.nB)
%     with nA, nB the outward edge normals of each cell in its own frame,
%     so the source is invariant under rigid rotor rotation;
%   * FEMM "theta" magnetisation expressions are evaluated per element
%     (radial magnetisation), as FEMM does.
%
% It is a reduced dual network, not identical to FEMM's A_z solution, and
% should be checked against FEMM before design sign-off.

if nargin < 2 || isempty(ansFile), error('An FEMM .ans file is required.'); end
if nargin < 3 || isempty(opts), opts = struct(); end
opts = mec_defaults(opts);

model = parse_fem_model(char(femFile), opts);
mesh  = parse_femm_ans(char(ansFile), model);
net   = build_dual_network(model, mesh, opts);

mec = struct();
mec.model = model;
mec.mesh = mesh;
mec.network = net;
mec.options = opts;
mec.validation = struct();
mec.validation.meshAvailable = mesh.available;
mec.validation.nodeCount = size(mesh.nodes,1);
mec.validation.elementCount = size(mesh.elements,1);
mec.validation.stackLength_m = model.stackLength;
mec.validation.sharedEdgeCount = sum(~net.branchIsSlidingInterface & ~net.branchIsPeriodic);
mec.validation.networkBranchCount = net.branchCount;
mec.validation.boundaryEdgeCount = net.boundaryEdgeCount;
mec.validation.slidingInterfaceBranchCount = net.slidingInterfaceBranchCount;
mec.validation.periodicBranchCount = net.periodicBranchCount;
mec.validation.airgapBranchCount = numel(net.branchAirgapIDs);
mec.validation.rotorIronBranchCount = numel(net.branchRotorIronIDs);
mec.validation.statorIronBranchCount = numel(net.branchStatorIronIDs);
mec.validation.pmSourceBranchCount = numel(net.branchPMIDs);
mec.validation.circuitOrder = model.circuitOrder;
mec.validation.windingLabelCount = sum(arrayfun(@(L) L.circuitIndex>0 && abs(L.turns)>0,model.labels));
mec.validation.blockLabelIndexValid = all(mesh.blockLabelIndex >= 0 & ...
    mesh.blockLabelIndex < numel(model.labels));
mec.validation.networkConnected = net.connected;
mec.validation.pmCellCount = sum(net.cellIsPM);
mec.validation.rotorIronCellCount = sum(net.cellIsRotorIron);
mec.validation.statorIronCellCount = sum(net.cellIsStatorIron);
mec.validation.airgapCellCount = sum(net.cellIsAirgapOrAir);
mec.validation.obtuseTriangleFraction = net.obtuseTriangleFraction;
mec.validation.nonDelaunayOrdinaryEdgeFraction = net.nonDelaunayEdgeFraction;
mec.validation.dualPoint = opts.dualPoint;
mec.validation.notes = { ...
    'Mesh cell labels are taken from the fourth field of FEMM triangle records (zero-based).', ...
    'Triangle node IDs in this FEMM solution are zero-based.', ...
    'Branches are two unequal half paths (dual point to shared edge) in series; circumcentric dual by default.', ...
    'The periodic sector cut and periodic air-gap interface are explicitly coupled.', ...
    'PM magnetisation expressions containing theta are evaluated per element (radial magnetisation).', ...
    'Circuit indices and signed turns are parsed from FEMM block labels; use prepare_mec_operating_point to apply phase currents.', ...
    'Torque uses Arkkio''s area-weighted Maxwell stress over the stator-side Airgap annulus.', ...
    'Periodic Air Gap boundary is reduced to radial reluctance links, not FEMM analytic air-gap interpolation.'};
end

function opts = mec_defaults(opts)
d.mu0 = 4*pi*1e-7;
d.maxNonlinearIterations = 80;
d.nonlinearTolerance = 2e-4;
d.permeabilityRelaxation = 0.5;
d.initialIronB_T = 0.8;
d.stackLengthOverride_m = [];
d.airgapMaterialName = 'Airgap';
d.torqueBins = 720;
d.computeTorque = true;
d.verbose = true;
d.dualPoint = 'circumcenter';
d.windingSubFilaments = 16;
d.gapTangentialLinks = false;
f = fieldnames(d);
for k=1:numel(f)
    if ~isfield(opts,f{k}) || isempty(opts.(f{k})), opts.(f{k})=d.(f{k}); end
end
validateattributes(opts.mu0,{'numeric'},{'scalar','positive','finite'});
validateattributes(opts.maxNonlinearIterations,{'numeric'},{'scalar','integer','>=',1});
validateattributes(opts.nonlinearTolerance,{'numeric'},{'scalar','positive'});
validateattributes(opts.permeabilityRelaxation,{'numeric'},{'scalar','>',0,'<=',1});
validateattributes(opts.torqueBins,{'numeric'},{'scalar','integer','>=',36});
if ~any(strcmpi(opts.dualPoint,{'circumcenter','centroid'}))
    error('opts.dualPoint must be ''circumcenter'' or ''centroid''.');
end
end


function model = parse_fem_model(file, opts)
if exist(file,'file')~=2, error('FEMM file not found: %s',file); end
lines = regexp(fileread(file),'\r\n|\n|\r','split');
model.lengthUnit = lower(read_header_string(lines,'LengthUnits','meters'));
model.coordinateScaleToM = unit_scale(model.lengthUnit);
model.depth = read_header_number(lines,'Depth',0.05/model.coordinateScaleToM);
model.stackLength = model.depth*model.coordinateScaleToM;
model.stackLengthOverridden = false;
if isfield(opts,'stackLengthOverride_m') && ~isempty(opts.stackLengthOverride_m)
    validateattributes(opts.stackLengthOverride_m,{'numeric'},{'scalar','positive','finite'});
    model.stackLength = opts.stackLengthOverride_m;
    model.stackLengthOverridden = true;
end
if ~isfinite(model.stackLength) || model.stackLength<=0
    error('Invalid FEMM planar depth.');
end
[model.materials,model.materialOrder] = read_materials(lines);
model.boundaries = read_boundaries(lines);
[model.circuits,model.circuitOrder] = read_circuits(lines);
model.labels = read_block_labels(lines,model.coordinateScaleToM);
model.problemType = read_header_string(lines,'ProblemType','planar');
model.frequency = read_header_number(lines,'Frequency',0);
if isempty(model.labels), error('No FEMM block labels were parsed.'); end
if ~strcmpi(model.problemType,'planar')
    error('This dual network currently supports planar FEMM models only.');
end
% Resolve one-based material indices stored in .fem block labels.
for k=1:numel(model.labels)
    mi = model.labels(k).materialIndex;
    if mi>=1 && mi<=numel(model.materialOrder)
        model.labels(k).materialName = model.materialOrder{mi};
        M = model.materials(model.labels(k).materialName);
        model.labels(k).hcAngle_deg = M.hcAngle_deg;
        ci = model.labels(k).circuitIndex;
        if ci > 0 && ci <= numel(model.circuitOrder)
            model.labels(k).circuitName = model.circuitOrder{ci};
        elseif ci > numel(model.circuitOrder)
            error('Block label %d references invalid circuit index %d.',k,ci);
        else
            model.labels(k).circuitName = '';
        end
    else
        error('Block label %d has invalid material index %d.',k,mi);
    end
end
end

function mesh = parse_femm_ans(file, model)
if exist(file,'file')~=2, error('FEMM solution file not found: %s',file); end
lines = regexp(fileread(file),'\r\n|\n|\r','split');
% Exact text comparison avoids MATLAB-release-dependent regexp behaviour.
idx = find(strcmpi(strtrim(lines),'[Solution]'),1,'last');
if isempty(idx), error('No exact [Solution] section found in %s.',file); end
p = next_nonempty(lines,idx+1);
if p>numel(lines), error('Missing node count after [Solution].'); end
nNode = str2double(strtrim(lines{p})); p=p+1;
if ~isfinite(nNode) || nNode<3 || nNode~=floor(nNode)
    error('Invalid node count after [Solution]: %s',lines{p-1});
end
nodes = nan(nNode,2);
nodeExtra = nan(nNode,2);
for k=1:nNode
    if p>numel(lines), error('ANS node list truncated at node %d/%d.',k,nNode); end
    v=sscanf(lines{p},'%f'); p=p+1;
    if numel(v)<2, error('Malformed ANS node record %d.',k); end
    nodes(k,:)=v(1:2).';
    if numel(v)>=4, nodeExtra(k,:)=v(3:4).'; end
end
p=next_nonempty(lines,p);
if p>numel(lines), error('Missing element count after ANS node list.'); end
nElem=str2double(strtrim(lines{p})); p=p+1;
if ~isfinite(nElem) || nElem<1 || nElem~=floor(nElem)
    error('Invalid element count after ANS node list.');
end
elem=nan(nElem,8);
for k=1:nElem
    if p>numel(lines), error('ANS element list truncated at element %d/%d.',k,nElem); end
    v=sscanf(lines{p},'%f'); p=p+1;
    if numel(v)<8, error('Malformed FEMM triangle record %d: expected 8 fields, found %d.',k,numel(v)); end
    elem(k,:)=v(1:8).';
end
tri=round(elem(:,1:3)); % FEMM .ans node IDs are zero-based.
if any(tri(:)<0) || any(tri(:)>=nNode)
    error('FEMM triangle node index outside [0,%d].',nNode-1);
end
block=round(elem(:,4)); % FEMM .ans block-label IDs are zero-based.
if any(block<0) || any(block>=numel(model.labels))
    error('FEMM triangle block-label index outside [0,%d].',numel(model.labels)-1);
end
xy=nodes*model.coordinateScaleToM;
tri1=tri+1;
P1=xy(tri1(:,1),:); P2=xy(tri1(:,2),:); P3=xy(tri1(:,3),:);
cent=(P1+P2+P3)/3;
area=0.5*abs((P2(:,1)-P1(:,1)).*(P3(:,2)-P1(:,2)) - ...
             (P3(:,1)-P1(:,1)).*(P2(:,2)-P1(:,2)));
if any(area<=0) || any(~isfinite(area)), error('Degenerate FEMM triangle(s) found.'); end
mesh=struct('available',true,'nodes',xy,'nodeExtra',nodeExtra, ...
    'elements',elem,'triangles',tri1,'blockLabelIndex',block, ...
    'centroids',cent,'elementArea',area,'nodeCount',nNode, ...
    'elementCount',nElem,'boundaryEdgeCount',0);
end

function p=next_nonempty(lines,p)
while p<=numel(lines) && isempty(strtrim(lines{p})), p=p+1; end
end

function net=build_dual_network(model,mesh,opts)
tri=mesh.triangles; nCell=size(tri,1); xy=mesh.nodes; Ls=model.stackLength;
P1=xy(tri(:,1),:); P2=xy(tri(:,2),:); P3=xy(tri(:,3),:);
cent=mesh.centroids;

% ---- Triangle-local edges. Slot s=(k-1)*nCell+t is local edge k of cell t:
% k=1: nodes 1-2, k=2: nodes 2-3, k=3: nodes 3-1.
eAll=[tri(:,[1 2]); tri(:,[2 3]); tri(:,[3 1])];
nSlot=3*nCell;
slotCell=repmat((1:nCell).',3,1);
ev=xy(eAll(:,2),:)-xy(eAll(:,1),:);
elen=sqrt(sum(ev.^2,2));
orient=sign((P2(:,1)-P1(:,1)).*(P3(:,2)-P1(:,2))-(P3(:,1)-P1(:,1)).*(P2(:,2)-P1(:,2)));
or3=repmat(orient,3,1);
nOut=[ev(:,2) -ev(:,1)]./[elen elen].*[or3 or3];   % outward unit normal per slot
emid=0.5*(xy(eAll(:,1),:)+xy(eAll(:,2),:));

% Dual points: centroid and circumcentre.
cc=circumcenters(P1,P2,P3);
hG=sum((emid-cent(slotCell,:)).*nOut,2);   % centroid-to-edge distance (>0)
hC=sum((emid-cc(slotCell,:)).*nOut,2);     % = |e|*cot(opposite angle)/2 (signed)
if any(hG<=0) || any(~isfinite(hC)), error('Invalid triangle edge geometry.'); end
angTri=triangle_angles(P1,P2,P3);
obtuseFrac=mean(max(angTri,[],2)>pi/2);

% Unique primal edges.
eSorted=sort(eAll,2);
[~,~,edgeGroup]=unique(eSorted,'rows');
edgeCount=accumarray(edgeGroup,1);
if any(edgeCount>2), error('Non-manifold FEMM mesh: an edge belongs to >2 triangles.'); end
firstSlot=accumarray(edgeGroup,(1:nSlot).',[],@min);
lastSlot =accumarray(edgeGroup,(1:nSlot).',[],@max);
internal=edgeCount==2; boundary=edgeCount==1;

% ---- Materials per cell.
labelIdx=mesh.blockLabelIndex+1;
matName=cell(nCell,1); matIdx=zeros(nCell,1); mur=zeros(nCell,1);
hc=zeros(nCell,1); mdir=zeros(nCell,2); bh=cell(nCell,1);
isPM=false(nCell,1); isRotor=false(nCell,1); isStator=false(nCell,1); isAir=false(nCell,1);
for k=1:nCell
    L=model.labels(labelIdx(k)); M=model.materials(L.materialName);
    matName{k}=L.materialName; matIdx(k)=L.materialIndex;
    mur(k)=0.5*(M.murx+M.mury); hc(k)=M.hc; bh{k}=M.bh;
    isPM(k)=abs(M.hc)>0;
    isRotor(k)=~isempty(regexpi(L.materialName,'rotor')) && ~isPM(k);
    isStator(k)=~isempty(regexpi(L.materialName,'stator'));
    isAir(k)=~isempty(regexpi(L.materialName,'air')) || ~isempty(regexpi(L.materialName,'gap'));
    if isPM(k)
        ang=resolve_mag_angle(L,cent(k,:));
        mdir(k,:)=[cosd(ang),sind(ang)];
    end
end

% ---- Ordinary branches across shared edges.
sA=firstSlot(internal); sB=lastSlot(internal);
B0=new_branch_set(numel(sA));
B0.cells=[slotCell(sA) slotCell(sB)];
B0.slotA=sA; B0.slotB=sB;
B0.hAc=hC(sA); B0.hBc=hC(sB); B0.hAg=hG(sA); B0.hBg=hG(sB);
B0.area=elen(sA)*Ls; B0.normalA=nOut(sA,:); B0.normalB=nOut(sB,:);
B0.edgeNodes=[eAll(sA,:) eAll(sB,:)];
cotSum=(B0.hAc+B0.hBc)./elen(sA);
nonDelaunayFrac=mean(cotSum<=0);

% ---- Air-gap label and torque annulus.
labelMeanR=nan(numel(model.labels),1);
cr=sqrt(sum(cent.^2,2));
for k=1:numel(model.labels)
    ix=find(labelIdx==k);
    if ~isempty(ix), labelMeanR(k)=mean(cr(ix)); end
end
airLabels=[];
for k=1:numel(model.labels)
    if ~isempty(regexpi(model.labels(k).materialName,opts.airgapMaterialName)) && isfinite(labelMeanR(k))
        airLabels(end+1)=k; %#ok<AGROW>
    end
end
if isempty(airLabels)
    airLabel=[]; airRadius=NaN;
else
    [airRadius,jj]=max(labelMeanR(airLabels)); airLabel=airLabels(jj);
end
isTorqueAirCell=false(nCell,1);
if ~isempty(airLabel), isTorqueAirCell=(labelIdx==airLabel); end
annRi=NaN; annRo=NaN;
if any(isTorqueAirCell)
    nr=sqrt(sum(xy(unique(tri(isTorqueAirCell,:)),:).^2,2));
    annRi=min(nr); annRo=max(nr);
    airRadius=0.5*(annRi+annRo);
end

% ---- Sliding interface rings (rotor-side and stator-side boundary arcs).
bSlot=firstSlot(boundary);
bm=emid(bSlot,:); br=sqrt(sum(bm.^2,2)); ba=mod(atan2(bm(:,2),bm(:,1)),2*pi);
ring=struct('available',false);
interfacePairCount=0;
rGapMid=NaN;
if isfinite(airRadius)
    rKey=round(br*1e6)/1e6;
    [rVals,~,rGroup]=unique(rKey);
    rCount=accumarray(rGroup,1);
    candidates=find(abs(rVals-airRadius)<0.003 & rCount>=20);
    if numel(candidates)>=2
        [~,ord]=sort(rCount(candidates),'descend'); candidates=candidates(ord(1:2));
        [~,ord2]=sort(rVals(candidates),'ascend'); candidates=candidates(ord2);
        in=find(rGroup==candidates(1)); out=find(rGroup==candidates(2));
        [~,si]=sort(ba(in)); [~,so]=sort(ba(out)); in=in(si); out=out(so);
        sR=bSlot(in); sS=bSlot(out);
        ring.available=true;
        ring.sector=pi;
        ring.gap=mean(br(out))-mean(br(in));
        ring.rotor=ring_side(sR,slotCell,ba(in),elen,hC,hG,nOut,eAll);
        ring.stator=ring_side(sS,slotCell,ba(out),elen,hC,hG,nOut,eAll);
        rGapMid=0.5*(mean(br(in))+mean(br(out)));
        interfacePairCount=numel(in);
        if ring.gap<=0, error('Sliding-interface ring radii are not ordered.'); end
    else
        warning('MEC:AirgapInterfaceNotFound','Could not identify two concentric sliding-interface boundary rings.');
    end
end
if ~isfinite(rGapMid), rGapMid=airRadius; end
cellIsRotorSide=cr<rGapMid;

% ---- Periodic cut links (BdryType 4, 180-degree sector).
Bper=new_branch_set(0);
periodicPairCount=0;
periodicTypePresent=false;
if ~isempty(model.boundaries)
    btTypes=[model.boundaries.type];
    periodicTypePresent=any(btTypes==4);
    if any(btTypes==5)
        warning('MEC:AntiPeriodicNotImplemented','Antiperiodic sector boundaries are not implemented; only BdryType=4 is mapped.');
    end
end
if periodicTypePresent
    z=find(min(ba,2*pi-ba)<1e-6);
    p=find(abs(ba-pi)<1e-6);
    [~,sz]=sort(br(z)); [~,sp]=sort(br(p)); z=z(sz); p=p(sp);
    if numel(z)==numel(p) && ~isempty(z) && max(abs(br(z)-br(p)))<1e-8
        sZ=bSlot(z); sP=bSlot(p);
        Bper=new_branch_set(numel(z));
        Bper.cells=[slotCell(sZ) slotCell(sP)];
        Bper.slotA=sZ; Bper.slotB=sP;
        Bper.hAc=hC(sZ); Bper.hBc=hC(sP); Bper.hAg=hG(sZ); Bper.hBg=hG(sP);
        Bper.area=0.5*(elen(sZ)+elen(sP))*Ls;
        Bper.normalA=nOut(sZ,:); Bper.normalB=nOut(sP,:);
        Bper.shiftB=ones(numel(z),1);   % b is one sector (pi) away from a
        Bper.isPeriodic=true(numel(z),1);
        Bper.edgeNodes=[eAll(sZ,:) eAll(sP,:)];
        periodicPairCount=numel(z);
    else
        warning('MEC:PeriodicPairMismatch','Periodic cut boundaries could not be paired by radial position.');
    end
end

% ---- Tangential permeance of the periodic-air-gap layer.
% FEMM's periodic air-gap element solves Laplace's equation in the
% unmeshed annulus between the two rings, so it carries tangential as well
% as radial flux. The radial sliding links carry only the radial part. The
% tangential part is added as air strips of thickness gap/2 on each side,
% linking neighbouring ring cells (rotor strips rotate with the rotor,
% stator strips are fixed). Their flux enters and leaves each cell through
% its ring edge, which keeps the per-cell flux balance exact.
Bgt=new_branch_set(0);
if ring.available && opts.gapTangentialLinks
    Bgt=concat_branch_sets(gap_tangential_links(ring.rotor,ring.gap,Ls,mean(br(in))), ...
                           gap_tangential_links(ring.stator,ring.gap,Ls,mean(br(out))));
end

% ---- Base sliding links at zero rotor angle.
if ring.available
    Bsl=mec_build_sliding_links(ring,0,Ls);
else
    Bsl=new_branch_set(0);
end

Ball=concat_branch_sets(concat_branch_sets(concat_branch_sets(B0,Bper),Bgt),Bsl);
isGapTan=[false(numel(B0.slotA)+numel(Bper.slotA),1); true(numel(Bgt.slotA),1); false(numel(Bsl.slotA),1)];
a=Ball.cells(:,1); b=Ball.cells(:,2); nb=numel(a);

% ---- PM branch MMF (own-frame normals: invariant under rigid rotation).
mA=sum(mdir(a,:).*Ball.normalA,2); mB=sum(mdir(b,:).*Ball.normalB,2);
FpmC=hc(a).*Ball.hAc.*mA - hc(b).*Ball.hBc.*mB;
FpmG=hc(a).*Ball.hAg.*mA - hc(b).*Ball.hBg.*mB;

% ---- Initial permeability.
muCell=mur;
for k=1:nCell
    if ~isempty(bh{k}) && size(bh{k},1)>=2
        muCell(k)=bh_secant_mu(bh{k},opts.initialIronB_T,opts.mu0);
    else
        muCell(k)=max(mur(k),1e-5);
    end
end
Ball.cellIsNonlinear=cellfun(@(x) ~isempty(x) && size(x,1)>=2,bh); Ball.cellMuRBase=mur;
[R,~,~,~,useC]=mec_branch_reluctance(Ball,muCell,opts.mu0,opts.dualPoint);
inc=sparse([a;b],[1:nb,1:nb],[ones(nb,1);-ones(nb,1)],nCell,nb);
connected=dual_connected(nCell,a,b);
if ~connected
    warning('MEC:DisconnectedDualGraph','Dual mesh graph remains disconnected after air-gap coupling.');
end

kind=cell(nb,1);
for q=1:nb
    if Ball.isSliding(q), kind{q}='sliding_airgap_coupling';
    elseif Ball.isPeriodic(q), kind{q}='periodic_sector_link';
    elseif isPM(a(q)) || isPM(b(q)), kind{q}='permanent_magnet';
    elseif isAir(a(q)) || isAir(b(q)), kind{q}='airgap_or_air';
    elseif isRotor(a(q)) || isRotor(b(q)), kind{q}='rotor_iron_or_interface';
    elseif isStator(a(q)) || isStator(b(q)), kind{q}='stator_iron_or_interface';
    else, kind{q}='other'; end
end

% ---- Stator A_z reconstruction data (stream function of edge flux).
% For every edge slot s of a stator-side cell, with outward flux fs and
% primal edge n1->n2: A(n2)-A(n1) = orient(cell)*fs/depth. Boundary edges
% without a branch carry zero flux (FEMM A = const on flux-free boundaries).
statCells=find(~cellIsRotorSide);
statSlots=[statCells; statCells+nCell; statCells+2*nCell];
statNodes=unique(tri(statCells,:));
[~,rootLocal]=max(sum(xy(statNodes,:).^2,2));
statorA=struct('slots',statSlots,'n1',eAll(statSlots,1),'n2',eAll(statSlots,2), ...
    'sign',orient(slotCell(statSlots)),'nodes',statNodes,'rootNode',statNodes(rootLocal));

% ---- Coil regions (circuit-assigned labels) and sub-filaments.
coil=build_coil_regions(model,mesh,labelIdx,opts.windingSubFilaments);

branchPMMask=isPM(a)|isPM(b);
branchRotorMask=isRotor(a)|isRotor(b);
branchStatorMask=isStator(a)|isStator(b);
branchAirMask=Ball.isSliding|isAir(a)|isAir(b);
net=struct('cellCount',nCell,'branchCount',nb,'cellMaterialName',{matName}, ...
    'cellMaterialIndex',matIdx,'cellBlockLabelIndex',labelIdx-1, ...
    'cellCentroids',cent,'cellCircumcenters',cc,'cellArea',mesh.elementArea, ...
    'cellIsPM',isPM,'cellIsRotorIron',isRotor,'cellIsStatorIron',isStator, ...
    'cellIsAirgapOrAir',isAir,'cellHc_Apm',hc,'cellMagnetization',mdir, ...
    'cellBH',{bh},'cellMuRBase',mur,'cellMuRInitial',muCell, ...
    'cellIsNonlinear',cellfun(@(x) ~isempty(x) && size(x,1)>=2,bh), ...
    'cellIsRotorSide',cellIsRotorSide,'cellRotation_rad',zeros(nCell,1), ...
    'slotNormal',nOut,'slotLength_m',elen,'slotNodes',eAll, ...
    'branchCells',[a b],'branchEdgeNodes',Ball.edgeNodes, ...
    'branchSlotA',Ball.slotA,'branchSlotB',Ball.slotB, ...
    'branchHa_c_m',Ball.hAc,'branchHb_c_m',Ball.hBc, ...
    'branchHa_g_m',Ball.hAg,'branchHb_g_m',Ball.hBg,'branchGap_m',Ball.gap, ...
    'branchNormalA',Ball.normalA,'branchNormalB',Ball.normalB,'branchShiftB',Ball.shiftB, ...
    'branchIsSlidingInterface',Ball.isSliding,'branchIsPeriodic',Ball.isPeriodic, ...
    'branchIsGapTangential',isGapTan, ...
    'branchIsPMPath',branchPMMask,'periodicCellPairs',[a(Ball.isPeriodic) b(Ball.isPeriodic)], ...
    'branchIsRotorIronPath',branchRotorMask,'branchIsStatorIronPath',branchStatorMask, ...
    'branchIsAirgapPath',branchAirMask, ...
    'branchNormal',Ball.normalA,'branchLength_m',Ball.hAg+Ball.hBg+Ball.gap,'branchArea_m2',Ball.area, ...
    'branchMMF_PM_c_At',FpmC,'branchMMF_PM_g_At',FpmG, ...
    'branchMMF_PM_only_At',FpmC.*useC+FpmG.*~useC, ...
    'branchMMF_winding_At',zeros(nb,1), ...
    'branchMMF_PM_At',FpmC.*useC+FpmG.*~useC, ...
    'branchReluctanceInitial_Hinv',R, ...
    'branchPermeanceInitial_H',1./R,'branchAirgapPermeanceInitial_H',1./R(branchAirMask), ...
    'branchAirgapIDs',find(branchAirMask),'branchRotorIronIDs',find(branchRotorMask), ...
    'branchStatorIronIDs',find(branchStatorMask),'branchPMIDs',find(branchPMMask), ...
    'branchKind',{kind},'incidence',inc,'connected',connected, ...
    'airgapLabelIndex',airLabel,'airgapRadius_m',airRadius, ...
    'torqueAnnulusInnerRadius_m',annRi,'torqueAnnulusOuterRadius_m',annRo, ...
    'torqueAirgapCellMask',isTorqueAirCell,'boundaryEdgeCount',sum(boundary), ...
    'slidingInterfaceBranchCount',sum(Ball.isSliding),'periodicBranchCount',periodicPairCount, ...
    'slidingRingEdgeCount',interfacePairCount,'ring',ring,'slidingGapMidRadius_m',rGapMid, ...
    'statorA',statorA,'coilRegions',coil, ...
    'obtuseTriangleFraction',obtuseFrac,'nonDelaunayEdgeFraction',nonDelaunayFrac, ...
    'dualPoint',opts.dualPoint,'rotorAngle_deg',0, ...
    'sectorAngle_rad',pi,'sectorRepeatCount',2,'mu0',opts.mu0);
[~,FpmNet]=mec_branch_reluctance(net,muCell,opts.mu0,opts.dualPoint);
net.branchMMF_PM_only_At=FpmNet;
net.branchMMF_PM_At=FpmNet;
end

function S=new_branch_set(n)
S=struct('cells',zeros(n,2),'slotA',zeros(n,1),'slotB',zeros(n,1), ...
    'hAc',zeros(n,1),'hBc',zeros(n,1),'hAg',zeros(n,1),'hBg',zeros(n,1), ...
    'gap',zeros(n,1),'area',zeros(n,1),'normalA',zeros(n,2),'normalB',zeros(n,2), ...
    'shiftB',zeros(n,1),'isPeriodic',false(n,1),'isSliding',false(n,1), ...
    'edgeNodes',zeros(n,4));
end

function C=concat_branch_sets(A,B)
f=fieldnames(A); C=A;
for k=1:numel(f), C.(f{k})=[A.(f{k}); B.(f{k})]; end
end

function S=gap_tangential_links(side,gap,Ls,rRing)
% Air strip of thickness gap/2 along the ring: neighbour-to-neighbour links.
[th,o]=sort(side.theta); n=numel(th);
j1=o; j2=o([2:n 1]);
dth=[diff(th); th(1)+pi-th(n)];
keep=side.cell(j1)~=side.cell(j2) & dth>0;
j1=j1(keep); j2=j2(keep); dth=dth(keep); m=numel(j1);
S=new_branch_set(m);
S.cells=[side.cell(j1) side.cell(j2)];
S.slotA=side.slot(j1); S.slotB=side.slot(j2);
w=0.5*gap;
% Radial half paths inside each cell rescaled to the strip cross-section.
S.hAc=max(side.hc(j1),0.25*side.hg(j1)).*w./side.len(j1);
S.hBc=max(side.hc(j2),0.25*side.hg(j2)).*w./side.len(j2);
S.hAg=side.hg(j1).*w./side.len(j1); S.hBg=side.hg(j2).*w./side.len(j2);
S.gap=rRing*dth;            % tangential strip length (air)
S.area=w*Ls*ones(m,1);
S.normalA=side.normal(j1,:); S.normalB=side.normal(j2,:);
last=find(keep,1,'last');
S.shiftB=zeros(m,1);
if ~isempty(last) && last==n, S.shiftB(end)=1; end   % closes across the periodic cut
S.edgeNodes=[side.nodes(j1,:) side.nodes(j2,:)];
end

function R=ring_side(slots,slotCell,theta,elen,hC,hG,nOut,eAll)
R=struct('slot',slots,'cell',slotCell(slots),'theta',mod(theta,pi), ...
    'len',elen(slots),'hc',hC(slots),'hg',hG(slots),'normal',nOut(slots,:), ...
    'nodes',eAll(slots,:));
end

function cc=circumcenters(P1,P2,P3)
b=P2-P1; c=P3-P1;
d=2*(b(:,1).*c(:,2)-b(:,2).*c(:,1));
b2=sum(b.^2,2); c2=sum(c.^2,2);
ux=(c(:,2).*b2-b(:,2).*c2)./d;
uy=(b(:,1).*c2-c(:,1).*b2)./d;
cc=P1+[ux uy];
end

function A=triangle_angles(P1,P2,P3)
A=[vang(P2-P1,P3-P1) vang(P3-P2,P1-P2) vang(P1-P3,P2-P3)];
end
function a=vang(u,v)
a=atan2(abs(u(:,1).*v(:,2)-u(:,2).*v(:,1)),sum(u.*v,2));
end

function coil=build_coil_regions(model,mesh,labelIdx,nSub)
coil=struct('label',{},'circuitIndex',{},'turns',{},'cells',{},'area_m2',{}, ...
    'filamentXY',{},'filamentWeight',{});
nSide=max(1,round(sqrt(nSub)));
for q=1:numel(model.labels)
    Lq=model.labels(q);
    if Lq.circuitIndex<1 || abs(Lq.turns)<eps, continue; end
    cells=find(labelIdx==q);
    if isempty(cells)
        fxy=[Lq.x Lq.y]; fw=1; area=0;
    else
        A=mesh.elementArea(cells); P=mesh.centroids(cells,:);
        th=atan2(P(:,2),P(:,1)); rr=sqrt(sum(P.^2,2));
        ia=quantile_bins(th,A,nSide); ir=quantile_bins(rr,A,nSide);
        grp=(ia-1)*nSide+ir;
        [ug,~,gi]=unique(grp);
        wa=accumarray(gi,A); fx=accumarray(gi,A.*P(:,1))./wa; fy=accumarray(gi,A.*P(:,2))./wa;
        fxy=[fx fy]; fw=wa/sum(wa); area=sum(A);
    end
    coil(end+1)=struct('label',q,'circuitIndex',Lq.circuitIndex,'turns',Lq.turns, ...
        'cells',cells,'area_m2',area,'filamentXY',fxy,'filamentWeight',fw); %#ok<AGROW>
end
end

function idx=quantile_bins(v,w,n)
[vs,o]=sort(v); cw=cumsum(w(o))/sum(w);
ib=min(n,floor(cw*n*(1-1e-12))+1);
idx=zeros(size(v)); idx(o)=ib;
end


function angle=resolve_mag_angle(L,xy)
% FEMM evaluates magnetisation-direction expressions per element, with
% theta = polar angle of the element (degrees). "theta" -> radial,
% "theta + 180" -> radially inward.
s=strtrim(L.magDir);
if isempty(s)
    angle=L.hcAngle_deg;
elseif ~isempty(regexpi(s,'theta'))
    angle=atan2d(xy(2),xy(1));
    tok=regexp(s,'theta\s*([+-])\s*([0-9.eE+-]+)','tokens','once');
    if ~isempty(tok)
        off=str2double(tok{2}); if strcmp(tok{1},'-'), off=-off; end
        if isfinite(off), angle=angle+off; end
    end
else
    v=str2double(s);
    if isfinite(v), angle=v; else, angle=atan2d(xy(2),xy(1)); end
end
angle=mod(angle,360);
end

function mu=bh_secant_mu(bh,B,mu0)
% FEMM B-H tables are [B(T), H(A/m)]. Use secant permeability.
bh=sortrows(bh,1); Bq=max(1e-6,min(B,max(bh(:,1))));
Hq=interp1(bh(:,1),bh(:,2),Bq,'linear','extrap');
if ~isfinite(Hq) || Hq<=0
    kk=find(bh(:,2)>0,1,'first');
    if isempty(kk), mu=1; else, mu=bh(kk,1)/(mu0*bh(kk,2)); end
else
    mu=Bq/(mu0*Hq);
end
mu=min(max(mu,1),1e5);
end

function tf=dual_connected(n,a,b)
% Union-find, avoiding dependency on MATLAB graph objects.
parent=1:n; rankv=zeros(1,n);
for k=1:numel(a)
    ra=a(k); while parent(ra)~=ra, parent(ra)=parent(parent(ra)); ra=parent(ra); end
    rb=b(k); while parent(rb)~=rb, parent(rb)=parent(parent(rb)); rb=parent(rb); end
    if ra~=rb
        if rankv(ra)<rankv(rb), parent(ra)=rb;
        elseif rankv(ra)>rankv(rb), parent(rb)=ra;
        else, parent(rb)=ra; rankv(ra)=rankv(ra)+1; end
    end
end
root=1; while parent(root)~=root, root=parent(root); end; tf=true;
for k=2:n
    r=k; while parent(r)~=r, r=parent(r); end
    if r~=root, tf=false; return; end
end
end

function [mats,order]=read_materials(lines)
mats=containers.Map('KeyType','char','ValueType','any'); order={};
blocks=extract_tag_blocks(lines,'BeginBlock','EndBlock');
for k=1:numel(blocks)
    b=blocks{k}; name=kv_string(b,'BlockName',sprintf('Material_%d',k));
    mux=kv_number(b,'Mu_x',1); muy=kv_number(b,'Mu_y',mux);
    hc=kv_number(b,'H_c',0); hca=kv_number(b,'H_cAngle',0);
    jre=kv_number(b,'J_re',0); jim=kv_number(b,'J_im',0); bh=read_bh(b);
    order{end+1}=name; %#ok<AGROW>
    mats(name)=struct('name',name,'murx',mux,'mury',muy,'hc',hc, ...
        'hcAngle_deg',hca,'J_re',jre,'J_im',jim,'bh',bh);
end
end


function boundaries=read_boundaries(lines)
boundaries=struct('name',{},'type',{});
blocks=extract_tag_blocks(lines,'BeginBdry','EndBdry');
for k=1:numel(blocks)
    b=blocks{k};
    boundaries(end+1)=struct('name',kv_string(b,'BdryName',sprintf('Boundary_%d',k)), ...
        'type',kv_number(b,'BdryType',0)); %#ok<AGROW>
end
end

function [circuits,order]=read_circuits(lines)
circuits=containers.Map('KeyType','char','ValueType','any'); order={};
blocks=extract_tag_blocks(lines,'BeginCircuit','EndCircuit');
for k=1:numel(blocks)
    b=blocks{k}; name=kv_string(b,'CircuitName',sprintf('Circuit_%d',k));
    order{end+1}=name; %#ok<AGROW>
    circuits(name)=struct('name',name,'current_A',kv_number(b,'TotalAmps_re',0), ...
        'currentImag_A',kv_number(b,'TotalAmps_im',0),'type',kv_number(b,'CircuitType',0));
end
end

function labels=read_block_labels(lines,scale)
% FEMM .FEM block-label columns: x,y,blocktype,maxarea,circuit,magdir,group,turns,external.
labels=struct('x',{},'y',{},'materialIndex',{},'maxArea',{},'circuitIndex',{}, ...
    'circuitName',{},'group',{},'turns',{},'external',{},'magDir',{},'hidden',{}, ...
    'materialName',{},'hcAngle_deg',{});
idx=find(~cellfun(@isempty,regexpi(lines,'^\s*\[NumBlockLabels\]','once')),1,'first');
if isempty(idx), return; end
n=str2double(regexp(lines{idx},'=\s*(\d+)','tokens','once'));
for k=1:n
    s=strtrim(lines{idx+k}); q=regexp(s,'"([^"]*)"','tokens','once');
    mag=''; if ~isempty(q), mag=q{1}; end
    % Strip quoted text before parsing numeric fields.
    sn=regexprep(s,'"[^"]*"',''); v=sscanf(sn,'%f').';
    if numel(v)<9, error('Malformed block label record %d.',k); end
    if isempty(mag), mag=sprintf('%.15g',v(6)); end
    L=struct('x',v(1)*scale,'y',v(2)*scale,'materialIndex',round(v(3)), ...
        'maxArea',v(4),'circuitIndex',round(v(5)),'circuitName','', ...
        'magDir',mag,'group',round(v(7)),'turns',v(8), ...
        'external',round(v(9)),'hidden',0,'materialName','','hcAngle_deg',0);
    labels(end+1)=L; %#ok<AGROW>
end
end

function bh=read_bh(lines)
bh=zeros(0,2); idx=[]; n=0;
for k=1:numel(lines)
    t=regexp(lines{k},'<BHPoints>\s*=\s*(\d+)','tokens','once');
    if ~isempty(t), idx=k; n=str2double(t{1}); break; end
end
if isempty(idx) || n<=0, return; end
for k=idx+1:min(numel(lines),idx+n)
    v=sscanf(lines{k},'%f'); if numel(v)>=2, bh(end+1,:)=v(1:2).'; end %#ok<AGROW>
end
end

function blocks=extract_tag_blocks(lines,startTag,endTag)
blocks={}; active=false; cur={};
for k=1:numel(lines)
    if ~isempty(strfind(lines{k},['<' startTag '>'])) %#ok<STREMP>
        active=true; cur={};
    elseif active && ~isempty(strfind(lines{k},['<' endTag '>'])) %#ok<STREMP>
        blocks{end+1}=cur; active=false; %#ok<AGROW>
    elseif active
        cur{end+1}=lines{k}; %#ok<AGROW>
    end
end
end

function v=kv_string(lines,key,default)
v=default; pat=['<' regexptranslate('escape',key) '>\s*=\s*"([^"]*)"'];
for k=1:numel(lines), t=regexp(lines{k},pat,'tokens','once'); if ~isempty(t), v=t{1}; return; end, end
end
function v=kv_number(lines,key,default)
v=default; pat=['<' regexptranslate('escape',key) '>\s*=\s*([-+0-9.eE]+)'];
for k=1:numel(lines), t=regexp(lines{k},pat,'tokens','once'); if ~isempty(t), z=str2double(t{1}); if isfinite(z), v=z; end, return; end, end
end
function v=read_header_string(lines,key,default)
v=default; pat=['^\s*\[' regexptranslate('escape',key) '\]\s*=\s*"?([^"\r\n]*)'];
for k=1:numel(lines), t=regexp(lines{k},pat,'tokens','once'); if ~isempty(t), v=strtrim(t{1}); return; end, end
end
function v=read_header_number(lines,key,default)
v=default; pat=['^\s*\[' regexptranslate('escape',key) '\]\s*=\s*([-+0-9.eE]+)'];
for k=1:numel(lines), t=regexp(lines{k},pat,'tokens','once'); if ~isempty(t), z=str2double(t{1}); if isfinite(z), v=z; end, return; end, end
end
function s=unit_scale(u)
switch lower(strtrim(u))
    case {'meters','meter','m'}, s=1;
    case {'millimeters','millimeter','mm'}, s=1e-3;
    case {'centimeters','centimeter','cm'}, s=1e-2;
    case {'inches','inch','in'}, s=0.0254;
    case {'mils','mil'}, s=25.4e-6;
    otherwise, error('Unsupported FEMM length unit: %s',u);
end
end
