function S = mec_build_sliding_links(ring, phi, stackLength)
%MEC_BUILD_SLIDING_LINKS Rotor/stator links across the periodic air gap.
% Rotor ring edge k (rotor frame angle thetaR) sits at global angle
% thetaR+phi. Its image in the modelled sector is at t = thetaR+phi-k*sector.
% It is linked to the two stator ring cells bracketing t, with permeance
% split linearly by angle. Each link is a radial flux tube:
%   rotor dual point -> rotor ring edge -> gap layer -> stator ring edge -> stator dual point
% No rotor cell is wrapped: rotor cells keep their rigidly rotated
% positions. shiftB records how many sector rotations bring the stator cell
% next to the rotor cell, which is needed by the winding source.
sector=ring.sector;
Rr=ring.rotor; Ss=ring.stator;
[thS,o]=sort(Ss.theta);
nS=numel(thS);
angExt=[thS-sector; thS; thS+sector];
idxExt=[o; o; o];
shExt=[-ones(nS,1); zeros(nS,1); ones(nS,1)];   % ext copy sits one sector away
nR=numel(Rr.slot);
target=Rr.theta+phi;
kWrap=floor(target/sector);
t=target-kWrap*sector;

ia=zeros(2*nR,1); ib=zeros(2*nR,1); w=zeros(2*nR,1); sh=zeros(2*nR,1);
ir=zeros(2*nR,1); is=zeros(2*nR,1); base=zeros(2*nR,1); n=0;
for k=1:nR
    kk=find(angExt<=t(k),1,'last');
    if isempty(kk), kk=1; end
    if kk>=numel(angExt), kk=numel(angExt)-1; end
    da=angExt(kk+1)-angExt(kk);
    if da<=0, continue; end
    w2=max(0,min(1,(t(k)-angExt(kk))/da)); w1=1-w2;
    j1=idxExt(kk); j2=idxExt(kk+1);
    bArea=0.5*(Rr.len(k)+w1*Ss.len(j1)+w2*Ss.len(j2))*stackLength;
    if w1>1e-8
        n=n+1; ir(n)=k; is(n)=j1; w(n)=w1; base(n)=bArea; sh(n)=kWrap(k)+shExt(kk);
    end
    if w2>1e-8
        n=n+1; ir(n)=k; is(n)=j2; w(n)=w2; base(n)=bArea; sh(n)=kWrap(k)+shExt(kk+1);
    end
end
ir=ir(1:n); is=is(1:n); w=w(1:n); base=base(1:n); sh=sh(1:n);
if n==0, error('Rotor-stator sliding-interface interpolation generated no links.'); end
S=struct();
S.cells=[Rr.cell(ir) Ss.cell(is)];
S.slotA=Rr.slot(ir); S.slotB=Ss.slot(is);
S.hAc=Rr.hc(ir); S.hBc=Ss.hc(is); S.hAg=Rr.hg(ir); S.hBg=Ss.hg(is);
S.gap=ring.gap*ones(n,1);
S.area=base.*w;
S.normalA=Rr.normal(ir,:); S.normalB=Ss.normal(is,:);
S.shiftB=sh;
S.isPeriodic=false(n,1);
S.isSliding=true(n,1);
S.edgeNodes=[Rr.nodes(ir,:) Ss.nodes(is,:)];
end
