classdef UuvNavFilter < handle
    % UUVNAVFILTER  External B navigation using INS navigation outputs.
    %   f = UuvNavFilter(uuvNavConfig());
    %   [estimate, packetInfo] = f.step(insSample, arrivedFixes);
    % Times are seconds on one clock. See README_ja.md for sample fields.
    properties (Access = private)
        cfg
        nodes
        fixes
        baseX
        baseP
    end
    methods
        function obj = UuvNavFilter(cfg)
            if nargin == 0, cfg = uuvNavConfig(); end
            obj.cfg = checkConfig(cfg);
            obj.nodes = struct('s',{},'t',{},'x',{},'P',{});
            obj.fixes = emptyFixes();
        end

        function [out, info] = step(obj, s, arrivals)
            % Supply one new INS message and zero or more newly arrived fixes.
            if nargin < 3, arrivals = []; end
            s = checkSample(s);
            if ~isempty(arrivals) && ~isstruct(arrivals)
                error('UuvNav:Input','arrivals must be a struct array or [].');
            end
            if ~isempty(obj.nodes) && s.t <= obj.nodes(end).t
                error('UuvNav:Time','INS times must be strictly increasing.');
            end
            if isempty(obj.nodes) || s.reanchor
                cfg = obj.cfg;
                x = [s.ne; 0; zeros(3,1)];
                sd = [s.posStdM; s.headingStdDeg*pi/180; cfg.aPosStdM; ...
                      cfg.aHeadingStdDeg*pi/180];
                P = diag(sd.^2);
                obj.nodes = makeNode(s,x,P);
                obj.baseX = x;
                obj.baseP = P;
                obj.fixes = emptyFixes();
            else
                prev = obj.nodes(end);
                [x,P] = predict(prev.x,prev.P,prev.s,s,prev.t,s.t,obj.cfg);
                obj.nodes(end+1) = makeNode(s,x,P);
            end
            obj.trimHistory(s.t);
            info = repmat(struct('status','','nis',NaN), size(arrivals));
            inserted = false(size(arrivals));
            earliest = Inf;
            times = [obj.fixes.t];
            cutoff = max(obj.nodes(1).t,s.t-obj.cfg.historySec);
            for j = 1:numel(arrivals)
                [z,reason] = makeFix(arrivals(j));
                if isempty(reason)
                    if z.t < cutoff
                        reason = 'too_old';
                    elseif z.t > s.t
                        reason = 'future';
                    elseif any(times == z.t)
                        reason = 'duplicate';
                    end
                end
                if isempty(reason)
                    obj.fixes(end+1) = z;
                    times(end+1) = z.t; %#ok<AGROW>
                    earliest = min(earliest,z.t);
                    inserted(j) = true;
                else
                    info(j).status = reason;
                end
            end
            if any(inserted(:))
                [~,order] = sort([obj.fixes.t]);
                obj.fixes = obj.fixes(order);
                obj.replay(earliest);
                times = [obj.fixes.t];
                for j = find(inserted(:)).'
                    k = find(times == arrivals(j).t,1);
                    info(j).status = obj.fixes(k).status;
                    info(j).nis = obj.fixes(k).nis;
                end
            end
            n = obj.nodes(end);
            out.t = s.t;
            out.ne = n.x(1:2);
            out.headingCorrectionDeg = n.x(3)*180/pi;
            out.headingDeg = mod(s.headingDeg+out.headingCorrectionDeg,360);
            out.correctionNE = out.ne-s.ne;
            out.covNEHeading = n.P(1:3,1:3);  % [m,m,rad]
            sd = sqrt(max(diag(out.covNEHeading),0));
            out.posStdM = sd(1:2);
            out.headingStdDeg = sd(3)*180/pi;
        end
    end

    methods (Access = private)
        function trimHistory(obj,now)
            % Keep one INS checkpoint strictly before the admissible window.
            t = [obj.nodes.t];
            k = find(t < now-obj.cfg.historySec,1,'last');
            if isempty(k) || k == 1, return; end
            obj.baseX = obj.nodes(k).x;
            obj.baseP = obj.nodes(k).P;
            obj.nodes = obj.nodes(k:end);
            obj.fixes = obj.fixes([obj.fixes.t] > obj.nodes(1).t);
        end

        function replay(obj,earliest)
            ts = [obj.nodes.t];
            ft = [obj.fixes.t];
            base = find(ts < earliest,1,'last');
            if isempty(base)
                base = 1;
                x = obj.baseX; P = obj.baseP;
                atStart = find(ft == ts(1),1);
                if ~isempty(atStart)
                    [x,P] = obj.applyFix(x,P,atStart);
                end
                obj.nodes(1).x = x; obj.nodes(1).P = P;
            else
                x = obj.nodes(base).x; P = obj.nodes(base).P;
            end
            j = find(ft > ts(base),1);
            if isempty(j), j = numel(ft)+1; end
            for k = base+1:numel(ts)
                a = obj.nodes(k-1).s; b = obj.nodes(k).s;
                t = a.t;
                while j <= numel(ft) && ft(j) <= b.t
                    [x,P] = predict(x,P,a,b,t,ft(j),obj.cfg);
                    [x,P] = obj.applyFix(x,P,j);
                    t = ft(j);
                    j = j+1;
                end
                [x,P] = predict(x,P,a,b,t,b.t,obj.cfg);
                obj.nodes(k).x = x; obj.nodes(k).P = P;
            end
        end

        function [x,P] = applyFix(obj,x,P,k)
            z = obj.fixes(k);
            % A's navigation position is its true position plus x(4:5).
            c = cos(x(6)); s = sin(x(6));
            rot = [c -s;s c];
            baseline = rot*(x(1:2)+x(4:5)-z.aNE);
            H = [rot,zeros(2,1),rot,[-baseline(2);baseline(1)]];
            innovation = z.ne-(z.aNE+baseline);
            R = z.R;
            if isempty(R)
                d = baseline;
                if norm(d)<1e-6, d=z.ne-z.aNE; end
                rho = norm(d);
                if rho<1e-6
                    obj.fixes(k).status = 'geometry'; obj.fixes(k).nis = NaN;
                    return
                end
                er = d/rho; et = [-er(2);er(1)];
                slant = hypot(rho,z.depthDiffM);
                varRad = (slant/rho*obj.cfg.rangeStdM)^2 + ...
                    (z.depthDiffM/rho*obj.cfg.depthDifferenceStdM)^2;
                varTan = (rho*obj.cfg.bearingStdDeg*pi/180)^2;
                R = varRad*(er*er.')+varTan*(et*et.');
            end
            PH = P*H.';
            S = H*PH+R;
            S = (S+S.')/2;
            L = chol(S,'lower');
            whitened = L\innovation;
            nis = whitened.'*whitened;
            obj.fixes(k).nis = nis;
            if nis > obj.cfg.nisLimit
                obj.fixes(k).status = 'outlier';
                return
            end
            K = (PH/L.')/L;
            x = x+K*innovation;
            x(3) = atan2(sin(x(3)),cos(x(3)));
            T = eye(6)-K*H;
            P = T*P*T.'+K*R*K.';
            P = (P+P.')/2;
            obj.fixes(k).status = 'accepted';
        end
    end
end

function n = makeNode(s,x,P)
n = struct('s',s,'t',s.t,'x',x,'P',P);
end

function z = emptyFixes()
z = struct('t',{},'ne',{},'aNE',{},'depthDiffM',{},'R',{},'status',{},'nis',{});
end

function [x,P] = predict(x,P,a,b,t0,t1,cfg)
h = t1-t0;
if h == 0, return; end
interval = b.t-a.t;
v = (b.ne-a.ne)/interval;
g = zeros(2,1);
if b.yawCoupled
    c = cos(x(3)); s = sin(x(3));
    v = [c -s; s c]*v;
    g = [-v(2); v(1)];
end
x(1:2) = x(1:2)+v*h;
F = eye(6);
F(1:2,3) = g*h;
qp = cfg.insPosWalkM.^2;
qy = (cfg.insHeadingWalkDeg*pi/180)^2;
if cfg.useInsSigmaGrowth
    % Marginal INS variance growth is a proxy for unmodelled process noise.
    % Never assimilate successive filtered INS positions as independent fixes.
    qp = max(qp,(b.posStdM.^2-a.posStdM.^2)/interval);
    qy = max(qy,(b.headingStdDeg^2-a.headingStdDeg^2)*(pi/180)^2/interval);
end
qA = [cfg.aPosWalkM.^2; (cfg.aHeadingWalkDeg*pi/180)^2];
Q = diag([qp; qy; qA])*h;
% Exact discretization of white heading random walk for this constant velocity.
Q(1:2,1:2) = Q(1:2,1:2) + (qy*h^3/3)*(g*g.');
Q(1:2,3) = (qy*h^2/2)*g;
Q(3,1:2) = Q(1:2,3).';
P = F*P*F.'+Q;
P = (P+P.')/2;
end

function [z,why] = makeFix(f)
z = struct('t',NaN,'ne',[],'aNE',[],'depthDiffM',0,'R',[],'status','','nis',NaN);
why = 'invalid';
if ~isfield(f,'t') || ~finiteScalar(f.t) || ~isfield(f,'ne') || ...
        ~isfield(f,'aNE') || ~finitePair(f.ne) || ~finitePair(f.aNE)
    return
end
z.t = double(f.t); z.ne = double(f.ne(:)); z.aNE = double(f.aNE(:));
if isfield(f,'RNE') && ~isempty(f.RNE)
    R = f.RNE;
    if ~isnumeric(R) || ~isreal(R) || ~isequal(size(R),[2 2]) || ...
            any(~isfinite(R(:))) || norm(R-R.','fro') > 1e-10*max(1,norm(R,'fro'))
        return
    end
    R = double((R+R.')/2);
    [~,flag] = chol(R);
    if flag ~= 0, return; end
    z.R = R;
else
    dd = 0;
    if isfield(f,'depthDiffM') && ~isempty(f.depthDiffM), dd = f.depthDiffM; end
    if ~finiteScalar(dd), return; end
    z.depthDiffM = double(dd);
end
why = '';
end

function c = checkConfig(c)
required = fieldnames(uuvNavConfig());
if ~isstruct(c) || ~isscalar(c) || ~all(isfield(c,required))
    error('UuvNav:Config','Start with cfg = uuvNavConfig().');
end
vectors = {'insPosWalkM','aPosStdM','aPosWalkM'};
for i = 1:numel(vectors)
    key = vectors{i}; v = c.(key);
    if ~finitePair(v) || any(v(:)<0), error('UuvNav:Config','Invalid %s.',key); end
    c.(key) = double(v(:));
end
scalars = {'historySec','rangeStdM','bearingStdDeg','depthDifferenceStdM', ...
           'insHeadingWalkDeg','aHeadingStdDeg','aHeadingWalkDeg'};
for i = 1:numel(scalars)
    key = scalars{i}; v = c.(key);
    if ~finiteScalar(v) || v<0, error('UuvNav:Config','Invalid %s.',key); end
end
if min([c.historySec,c.rangeStdM,c.bearingStdDeg])<=0 || ...
        ~(isnumeric(c.nisLimit) && isreal(c.nisLimit) && isscalar(c.nisLimit) && c.nisLimit>0) || ...
        ~isFlag(c.useInsSigmaGrowth)
    error('UuvNav:Config','Check historySec, acoustic noise, nisLimit and sigma-growth flag.');
end
end

function s = checkSample(s)
needed = {'t','ne','headingDeg','posStdM','headingStdDeg'};
if ~isstruct(s) || ~isscalar(s) || ~all(isfield(s,needed)) || ...
        ~finiteScalar(s.t) || ~finitePair(s.ne) || ~finiteScalar(s.headingDeg) || ...
        ~finitePair(s.posStdM) || any(s.posStdM(:)<0) || ...
        ~finiteScalar(s.headingStdDeg) || s.headingStdDeg<0
    error('UuvNav:INS','Invalid INS message. Check time, N/E position, heading and 1-sigma fields.');
end
s.t = double(s.t); s.ne = double(s.ne(:)); s.posStdM = double(s.posStdM(:));
s.headingDeg = double(s.headingDeg); s.headingStdDeg = double(s.headingStdDeg);
if ~isfield(s,'yawCoupled'), s.yawCoupled = false; end
if ~isfield(s,'reanchor'), s.reanchor = false; end
if ~isFlag(s.yawCoupled) || ~isFlag(s.reanchor)
    error('UuvNav:INS','yawCoupled and reanchor must be 0 or 1.');
end
end

function yes = isFlag(v)
yes = (islogical(v) || isnumeric(v)) && isreal(v) && isscalar(v) && (v==0 || v==1);
end

function yes = finiteScalar(v)
yes = isnumeric(v) && isreal(v) && isscalar(v) && isfinite(v);
end

function yes = finitePair(v)
yes = isnumeric(v) && isreal(v) && isvector(v) && numel(v)==2 && all(isfinite(v(:)));
end
