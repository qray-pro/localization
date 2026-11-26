function selftest_uuv_nav()
% SELFTEST_UUV_NAV  Toolbox-free regression checks.
c = uuvNavConfig();
c.insPosWalkM = [0;0]; c.insHeadingWalkDeg = 0; c.useInsSigmaGrowth = false;
c.aPosStdM = [0;0]; c.aHeadingStdDeg = 0;
c.aPosWalkM = [0;0]; c.aHeadingWalkDeg = 0; c.nisLimit = Inf;

% With no acoustic information an arbitrary heading sequence and INS positions pass through.
f = UuvNavFilter(c);
for k = 0:10
    s = sample(k,[k;3*k],false); s.headingDeg = mod(358+k,360);
    y = f.step(s,[]); closeTo(y.ne,s.ne,1e-11); closeTo(y.headingDeg,s.headingDeg,1e-10);
    closeTo(y.posStdM,[4;4],1e-10); closeTo(y.headingStdDeg,8,1e-10);
end

% Independent scalar Kalman solution, including A's common position bias.
d = c; d.aPosStdM = [5;5]; f = UuvNavFilter(d); obs = fixAt(0,[10;0]); obs.RNE = 9*eye(2);
[y,r] = f.step(sample(0,[0;0],false),obs);
assert(strcmp(r.status,'accepted')); closeTo(y.ne(1),16*10/(16+25+9),1e-12);
closeTo(y.covNEHeading(1,1),16-16^2/(16+25+9),1e-12);
for k = 1:25
    obs.t = k; y = f.step(sample(k,[0;0],false),obs);
end
assert(y.covNEHeading(1,1) >= 16*25/(16+25)-1e-10);

% Exact-time replay across a pruned checkpoint, including out-of-order and repeated fixes.
d = uuvNavConfig(); d.historySec=7; d.nisLimit=Inf;
online = UuvNavFilter(d); delayed = UuvNavFilter(d);
z1 = fixAt(4.25,[4;0.8]); z2 = fixAt(7.75,[8;-0.2]); z3 = fixAt(9,[9.4;1]);
for k=0:12
    s = sample(k,[k;0.14*k],true);
    aa=[]; bb=[];
    if k==5, aa=z1; elseif k==8, aa=z2; elseif k==9, aa=z3; end
    if k==9, bb=z3; elseif k==10, bb=[z2 z1 z1]; end
    ya=online.step(s,aa); [yb,r]=delayed.step(s,bb);
    if k==8, closeTo(yb.ne,s.ne,1e-11); end
    if k==10, assert(strcmp(r(3).status,'duplicate')); end
end
closeTo(ya.ne,yb.ne,1e-9); closeTo(ya.covNEHeading,yb.covNEHeading,1e-10);
closeTo(ya.headingCorrectionDeg,yb.headingCorrectionDeg,1e-10);
[~,r]=delayed.step(sample(13,[13;0],true),z1); assert(strcmp(r.status,'too_old'));

% A past fix is discarded across a realignment, and a future timestamp is flagged.
s = sample(14,[230;156],false); s.reanchor=true; [y,r]=delayed.step(s,z3);
assert(strcmp(r.status,'too_old')); closeTo(y.ne,s.ne,1e-12);
[~,r]=delayed.step(sample(15,[231;156],false),fixAt(16,[230;156]));
assert(strcmp(r.status,'future'));

% A biased heading used in the displacement can be recovered, also through north crossing.
for coupled = [false true]
    f=UuvNavFilter(c);
    for k=0:120
        s=sample(k,k*[cosd(5);sind(5)],coupled); s.headingDeg=2;
        a=[]; if mod(k,10)==0, a=fixAt(k,[k;0]); a.RNE=0.01*eye(2); end
        y=f.step(s,a);
    end
    if coupled
        assert(abs(y.headingCorrectionDeg+5)<0.15 && abs(y.headingDeg-357)<0.15);
    else
        closeTo(y.headingCorrectionDeg,0,1e-12);
    end
    assert(min(eig(y.covNEHeading)) > -1e-10);
end

% Fractional rejected update must not change the end-of-step process covariance.
d = uuvNavConfig(); d.nisLimit=9.21; f1=UuvNavFilter(d); f2=UuvNavFilter(d);
for k=0:2
    s=sample(k,[3*k;k],true); s.headingStdDeg=8+k;
    a=[]; if k==2, a=fixAt(1.37,[9000;-5000]); a.RNE=eye(2); end
    y1=f1.step(s,[]); [y2,r]=f2.step(s,a);
end
assert(strcmp(r.status,'outlier')); closeTo(y1.ne,y2.ne,1e-11);
closeTo(y1.covNEHeading,y2.covNEHeading,1e-10);

% Reported uncertainty growth and radial/transverse covariance use the correct units.
d=c; d.useInsSigmaGrowth=true; f=UuvNavFilter(d);
s=sample(0,[0;0],false); f.step(s,[]); s.t=1; s.posStdM=[5;7]; s.headingStdDeg=9;
y=f.step(s,[]); closeTo(y.posStdM,[5;7],1e-12); closeTo(y.headingStdDeg,9,1e-11);
f=UuvNavFilter(c); s=sample(0,[100;0],false); z=fixAt(0,s.ne); z.aNE=[0;0]; z.RNE=[];
z.depthDiffM=75; y=f.step(s,z);
rad=(1.25*c.rangeStdM)^2; tanVar=(100*c.bearingStdDeg*pi/180)^2;
closeTo(diag(y.covNEHeading(1:2,1:2)),[16*rad/(16+rad);16*tanVar/(16+tanVar)],1e-10);

% Geographic input and output near Japan and across the dateline.
for origin = {[32.7,129.77],[35,179.99]}
    ne = [0 0; 17000 20000; -1200 1500];
    ll = uuvLocalNE('toLL',ne,origin{1});
    closeTo(uuvLocalNE('toNE',ll,origin{1}),ne,2e-7);
end
% Verify the CSV entry point, its causal handling of late messages and finite output.
[result,p,m]=demo_uuv_nav(false);
assert(height(result)>100 && any(strcmp(p.status,'accepted')) && all(isfinite(result.heading_deg)));
closeTo(m.position_rmse_m,[34.2269752762;9.6434161279],2e-6);
closeTo(m.heading_rmse_deg,[4.9379160205;2.0037370655],2e-6);
closeTo([result.north_m(end),result.east_m(end),result.heading_deg(end)], ...
    [790.55073505,50.02682359,338.81999304],2e-6);
assert(sum(strcmp(p.status,'accepted'))==162);

% Empty streams, duplicate packets, causality and malformed times at the public CSV interface.
fdir=fullfile(fileparts(mfilename('fullpath')),'examples');
ins=readtable(fullfile(fdir,'ins.csv')); ins=ins(1:15,:);
ac=readtable(fullfile(fdir,'acoustic.csv')); ac=ac(1,:);
ac.t_meas_s=0.25; ac.t_recv_s=3.25;
[noFix,emptyLog]=runUuvNav(ins,[],c); assert(height(emptyLog)==0);
ac=[ac;ac;ac;ac];
ac.t_recv_s(3)=ins.t_s(end)+4; ac.t_recv_s(4)=0;
[withFix,log]=runUuvNav(ins,ac,c);
assert(strcmp(log.status{1},'accepted') && strcmp(log.status{2},'duplicate'));
assert(strcmp(log.status{3},'after_end') && strcmp(log.status{4},'invalid_time'));
early=ins.t_s<3.25; closeTo(withFix.east_m(early),noFix.east_m(early),1e-12);
disp('UUV external navigation checks passed.');
end

function s=sample(t,ne,coupled)
s=struct('t',t,'ne',ne,'headingDeg',0,'posStdM',[4;4],'headingStdDeg',8, ...
    'yawCoupled',coupled,'reanchor',false);
end

function z=fixAt(t,ne)
z=struct('t',t,'ne',ne,'aNE',[80;20],'RNE',4*eye(2));
end

function closeTo(a,b,tol)
assert(isequal(size(a),size(b)) && max(abs(a(:)-b(:)))<=tol,'Numerical mismatch.');
end
