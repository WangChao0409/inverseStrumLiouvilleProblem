%% ============================================
%  Plot errors from updated Table 4 (Alg. 3) and Table 5 (Alg. 4)
% =============================================
clear; clc;

% ---------- noise levels ----------
noise = [1e-6 1e-5 1e-4 1e-3 1e-2];   % both algorithms now have 5 levels
edges = {'q_1','q_2','q_3','q_4','q_5'};

% ---------- Table 4 (Algorithm 3) : 5 x 5 ----------
MAE3 = [ ...
  0.0108 0.0061 0.0106 0.0050 0.0143;   % 1e-6
  0.0981 0.0633 0.0819 0.0916 0.1326;   % 1e-5
  0.5692 0.6148 0.9671 0.8159 0.9097;   % 1e-4
  5.2659 5.5810 9.4998 6.1040 8.3588;   % 1e-3
  141.3622 61.7377 91.9207 83.3993 122.5279];  % 1e-2

L23 = [ ...
  0.0148 0.0090 0.0142 0.0073 0.0298;   % 1e-6
  0.1310 0.0873 0.1266 0.1282 0.1813;   % 1e-5
  0.7859 0.8084 1.2832 1.0924 1.2868;   % 1e-4
  7.6026 7.7761 12.8785 8.5157 12.7513; % 1e-3
  199.5859 91.9652 146.9300 121.2652 181.4158]; % 1e-2

Linf3 = [ ...
  0.0688 0.0397 0.0476 0.0401 0.5199;  % 1e-6
  0.5194 0.2790 0.5976 0.4275 0.7678;  % 1e-5
  2.2983 2.3505 4.1248 3.3818 4.3716;  % 1e-4
  29.9384 24.7719 32.4260 32.7168 48.0774;  % 1e-3
  631.2708 365.5955 776.1733 390.9312 844.7145]; % 1e-2

% ---------- Table 5 (Algorithm 4) : 5 x 5 ----------
MAE4 = [ ...
  0.0023 0.0012 0.0179 0.0297 0.0255;  % 1e-6
  0.0064 0.0037 0.0751 0.1038 0.0542;  % 1e-5
  0.0200 0.0153 0.2009 0.2541 0.1146;  % 1e-4
  0.0375 0.0208 0.3399 0.3794 0.1823;  % 1e-3
  0.0993 0.1018 0.4432 0.4580 0.3083]; % 1e-2

L24 = [ ...
  0.0053 0.0017 0.0210 0.0425 0.0747;  % 1e-6
  0.0123 0.0059 0.0857 0.1411 0.1648;  % 1e-5
  0.0310 0.0196 0.2333 0.3246 0.3239;  % 1e-4
  0.0506 0.0281 0.3822 0.4578 0.4614;  % 1e-3
  0.1178 0.1332 0.5006 0.5331 0.5935]; % 1e-2

Linf4 = [ ...
  0.0361 0.0118 0.1013 0.1106 0.7936;  % 1e-6
  0.0557 0.0308 0.2718 0.3179 1.9298;  % 1e-5
  0.1048 0.0611 0.4202 0.6940 3.1831;  % 1e-4
  0.1334 0.0946 0.6121 0.9052 4.6153;  % 1e-3
  0.3114 0.3425 0.8182 0.9598 4.7538]; % 1e-2

%% ---------- Fig A: Averages across edges ----------
avg3 = [mean(MAE3,2), mean(L23,2), mean(Linf3,2)];
avg4 = [mean(MAE4,2), mean(L24,2), mean(Linf4,2)];

figure('Name','Averages','Color','w','Position',[80 80 1120 360]);

subplot(1,3,1);
loglog(noise, avg3(:,1), 'o-','LineWidth',1.7); hold on;
loglog(noise, avg4(:,1), 's-','LineWidth',1.7);
grid on; xlabel('noise level \eta'); ylabel('MAE');
legend('Alg. 3','Alg. 4','Location','northwest'); title('MAE (mean over q_1..q_5)');

subplot(1,3,2);
loglog(noise, avg3(:,2), 'o-','LineWidth',1.7); hold on;
loglog(noise, avg4(:,2), 's-','LineWidth',1.7);
grid on; xlabel('noise level \eta'); ylabel('||e||_{L^2}');
legend('Alg. 3','Alg. 4','Location','northwest'); title('L^2 error (mean)');

subplot(1,3,3);
loglog(noise, avg3(:,3), 'o-','LineWidth',1.7); hold on;
loglog(noise, avg4(:,3), 's-','LineWidth',1.7);
grid on; xlabel('noise level \eta'); ylabel('||e||_{L^\infty}');
legend('Alg. 3','Alg. 4','Location','northwest'); title('L^\infty error (mean)');

% saveas(gcf,'fig_error_avg_updated.png');

%% ---------- Fig B: Per-edge comparison (log–log), all 5 levels ----------
figure('Name','Per-edge','Color','w','Position',[60 60 1120 820]);
for k = 1:5
    % MAE
    subplot(5,3,3*(k-1)+1);
    loglog(noise, MAE3(:,k),'o-','LineWidth',1.4); hold on;
    loglog(noise, MAE4(:,k),'s-','LineWidth',1.4);
    grid on; if k==5, xlabel('\eta'); end
    ylabel(edges{k}); title('MAE'); if k==1, legend('Alg. 3','Alg. 4'); end

    % L2
    subplot(5,3,3*(k-1)+2);
    loglog(noise, L23(:,k),'o-','LineWidth',1.4); hold on;
    loglog(noise, L24(:,k),'s-','LineWidth',1.4);
    grid on; if k==5, xlabel('\eta'); end
    title('L^2');

    % Linf
    subplot(5,3,3*(k-1)+3);
    loglog(noise, Linf3(:,k),'o-','LineWidth',1.4); hold on;
    loglog(noise, Linf4(:,k),'s-','LineWidth',1.4);
    grid on; if k==5, xlabel('\eta'); end
    title('L^\infty');
end
sgtitle('Per-edge errors vs noise (Alg. 3 vs Alg. 4)');
% saveas(gcf,'fig_per_edge_updated.png');

%% ---------- Fig C (optional): Heatmaps of MAE ----------
figure('Name','Heatmaps','Color','w','Position',[80 80 1000 420]);

subplot(1,2,1);
imagesc(1:numel(edges), 1:numel(noise), log10(MAE3)); colorbar;
set(gca,'YTick',1:numel(noise),'YTickLabel',compose('%.0e',noise), ...
        'XTick',1:5,'XTickLabel',edges);
xlabel('edge'); ylabel('noise'); title('Alg. 3: log_{10} MAE');

subplot(1,2,2);
imagesc(1:numel(edges), 1:numel(noise), log10(MAE4)); colorbar;
set(gca,'YTick',1:numel(noise),'YTickLabel',compose('%.0e',noise), ...
        'XTick',1:5,'XTickLabel',edges);
xlabel('edge'); ylabel('noise'); title('Alg. 4: log_{10} MAE');

% saveas(gcf,'fig_heatmaps_updated.png');
