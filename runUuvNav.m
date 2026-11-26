function [result,packets] = runUuvNav(insInput, acousticInput, cfg)
% RUNUUVNAV  Causal replay of CSV files or MATLAB tables, one row per timestamp.
% [result,packets] = runUuvNav('examples/ins.csv','examples/acoustic.csv');
% acousticInput may be [] when no pings were received. See README_ja.md.
if nargin<3 || isempty(cfg), cfg = uuvNavConfig(); end
if nargin<2, acousticInput = []; end
ins = loadTable(insInput);
required = {'t_s','north_m','east_m','heading_deg','sigma_n_m','sigma_e_m','sigma_heading_deg'};
need(ins,required);
if height(ins)==0 || any(~isfinite(ins.t_s)) || any(diff(ins.t_s)<=0)
    error('UuvNav:Time','Provide at least one INS row with finite, strictly increasing times.');
end
if ~ismember('yaw_coupled',ins.Properties.VariableNames), ins.yaw_coupled = false(height(ins),1); end
if ~ismember('reanchor',ins.Properties.VariableNames), ins.reanchor = false(height(ins),1); end
requiredFix = {'t_meas_s','t_recv_s','b_n_m','b_e_m','a_n_m','a_e_m'};
if isempty(acousticInput) && ~istable(acousticInput)
    ac = array2table(zeros(0,6),'VariableNames',requiredFix);
else
    ac = loadTable(acousticInput);
end
need(ac,requiredFix);
if height(ac)==0
    % An empty, header-only CSV may have text-typed columns in readtable.
    ac = array2table(zeros(0,6),'VariableNames',requiredFix);
end
if ~ismember('depth_diff_m',ac.Properties.VariableNames), ac.depth_diff_m = zeros(height(ac),1); end
covNames = {'r_nn_m2','r_ne_m2','r_ee_m2'};
covCols = ismember(covNames,ac.Properties.VariableNames);
if any(covCols) && ~all(covCols)
    error('UuvNav:CSV','Supply all three covariance columns or omit all three.');
end
hasCov = all(covCols);
count = height(ac);
status = repmat({'after_end'},count,1);
nis = nan(count,1);
processedAt = nan(count,1);
validTimes = isfinite(ac.t_meas_s) & isfinite(ac.t_recv_s) & ac.t_meas_s<=ac.t_recv_s;
bad = find(~validTimes);
status(bad) = repmat({'invalid_time'},numel(bad),1);
ids = find(validTimes);
if ~isempty(ids)
    [~,order] = sortrows([ac.t_recv_s(ids),ids],[1 2]);
    ids = ids(order);
end
f = UuvNavFilter(cfg);
j = 1;
data = nan(height(ins),10);
blank = struct('t',0,'ne',[],'aNE',[],'depthDiffM',0,'RNE',[]);
for k = 1:height(ins)
    s = struct('t',ins.t_s(k),'ne',[ins.north_m(k);ins.east_m(k)], ...
        'headingDeg',ins.heading_deg(k),'posStdM',[ins.sigma_n_m(k);ins.sigma_e_m(k)], ...
        'headingStdDeg',ins.sigma_heading_deg(k),'yawCoupled',ins.yaw_coupled(k), ...
        'reanchor',ins.reanchor(k));
    first = j;
    while j<=numel(ids) && ac.t_recv_s(ids(j))<=s.t
        j = j+1;
    end
    batch = ids(first:j-1);
    fixes = repmat(blank,numel(batch),1);
    for m = 1:numel(batch)
        r = batch(m);
        fixes(m).t = ac.t_meas_s(r);
        fixes(m).ne = [ac.b_n_m(r);ac.b_e_m(r)];
        fixes(m).aNE = [ac.a_n_m(r);ac.a_e_m(r)];
        fixes(m).depthDiffM = ac.depth_diff_m(r);
        if hasCov
            vals = [ac.r_nn_m2(r),ac.r_ne_m2(r),ac.r_ee_m2(r)];
            if ~all(isnan(vals))
                fixes(m).RNE = [vals(1) vals(2);vals(2) vals(3)];
            end
        end
    end
    [y,info] = f.step(s,fixes);
    for m = 1:numel(batch)
        status{batch(m)} = info(m).status;
        nis(batch(m)) = info(m).nis;
        processedAt(batch(m)) = s.t;
    end
    data(k,:) = [y.t,y.ne.',y.headingDeg,y.posStdM.',y.headingStdDeg, ...
                 y.correctionNE.',y.headingCorrectionDeg];
end
names = {'t_s','north_m','east_m','heading_deg','sigma_n_m','sigma_e_m', ...
    'sigma_heading_deg','corr_n_m','corr_e_m','corr_heading_deg'};
result = array2table(data,'VariableNames',names);
packets = table(ac.t_meas_s,ac.t_recv_s,processedAt,status,nis, ...
    'VariableNames',{'t_meas_s','t_recv_s','t_processed_s','status','nis'});
end

function t = loadTable(input)
if istable(input), t = input; else, t = readtable(input); end
end

function need(t,names)
missing = names(~ismember(names,t.Properties.VariableNames));
if ~isempty(missing), error('UuvNav:CSV','Missing column: %s',missing{1}); end
end
