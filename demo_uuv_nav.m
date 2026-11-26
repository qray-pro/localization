function [result,packets,metrics] = demo_uuv_nav(showFigures)
% DEMO_UUV_NAV  Fixed synthetic log, 3 kt, 2-second attempts, 50% Bernoulli loss.
if nargin<1, showFigures = true; end
folder = fullfile(fileparts(mfilename('fullpath')),'examples');
ins = readtable(fullfile(folder,'ins.csv'));
truth = readtable(fullfile(folder,'truth.csv'));
ac = readtable(fullfile(folder,'acoustic.csv'));
[result,packets] = runUuvNav(ins,ac,uuvNavConfig());
posIns = hypot(ins.north_m-truth.north_m,ins.east_m-truth.east_m);
posExt = hypot(result.north_m-truth.north_m,result.east_m-truth.east_m);
yawIns = mod(ins.heading_deg-truth.heading_deg+180,360)-180;
yawExt = mod(result.heading_deg-truth.heading_deg+180,360)-180;
metrics = table({'INS';'External EKF'},[rootMeanSquare(posIns);rootMeanSquare(posExt)], ...
    [rootMeanSquare(yawIns);rootMeanSquare(yawExt)], ...
    'VariableNames',{'source','position_rmse_m','heading_rmse_deg'});
disp(metrics);
fprintf('Received %d pings. Accepted at arrival: %d.\n',height(ac),sum(strcmp(packets.status,'accepted')));
if ~showFigures, return; end
figure('Name','UUV external navigation','Color','w');
subplot(2,2,[1 3]);
plot(ac.b_e_m,ac.b_n_m,'.','Color',[0.70 0.75 0.78]); hold on;
plot(truth.east_m,truth.north_m,'k-','LineWidth',1.5);
plot(ins.east_m,ins.north_m,'--','Color',[0.83 0.34 0.10],'LineWidth',1.1);
plot(result.east_m,result.north_m,'Color',[0 0.38 0.65],'LineWidth',1.2);
axis equal; grid on; xlabel('East [m]'); ylabel('North [m]');
legend('Acoustic fix','Truth','INS','External EKF','Location','best'); title('B trajectory');
subplot(2,2,2);
plot(result.t_s,posIns,'--',result.t_s,posExt,'-','LineWidth',1.1);
grid on; ylabel('Horizontal error [m]'); xlabel('Time [s]'); legend('INS','External EKF');
subplot(2,2,4);
plot(result.t_s,yawIns,'--',result.t_s,yawExt,'-','LineWidth',1.1);
grid on; ylabel('Signed heading error [deg]'); xlabel('Time [s]'); legend('INS','External EKF');
end

function r = rootMeanSquare(x)
r = sqrt(mean(x.^2));
end
