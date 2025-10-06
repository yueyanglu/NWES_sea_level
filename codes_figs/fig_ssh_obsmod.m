% 
% comp_ssh_obsmod_mon_SLA_common & comp_ssh_obsmod_day_SLA_common.m 
% 
clear
homedir = getenv('HOME');
addpath(genpath([homedir '/funcs']));
addpath(genpath([homedir '/mytoolbox']));
addpath(genpath([homedir '/work_SL']));

%%

% ----- monthly
savename = [homedir '/work_SL/data_129/isobath200m/adt_iso200_mon_125deg.mat'];
ds_obs_m = load(savename);

savename = [homedir '/work_SL/data_129/isobath200m/ssh_mod_common_131.mat'];
ds_131 = load(savename);
savename = [homedir '/work_SL/data_129/isobath200m/ssh_mod_common_129.mat'];
ds_129 = load(savename);

% cat ATL 131 (1993-2001) and 129 (2002-2022)
ds_mod_m = struct('dtime_al',[ds_131.dtime_al; ds_129.dtime_al],...
                't_al',[ds_131.t_al ds_129.t_al+ds_131.nt],...
                'ssh_com_mod',[ds_131.ssh_com_mod ds_129.ssh_com_mod],...
                'fnm_commonpoints', ds_131.fnm_commonpoints,...
                'nt',ds_131.nt + ds_129.nt);

% ----- daily
savename = [homedir '/work_SL/data_129/isobath200m/adt_iso200_day_125deg.mat'];
ds_obs_d = load(savename);
% 
savename = [homedir '/work_SL/data_129/isobath200m/ssh_mod_common_129_day.mat'];
ds_mod_d = load(savename);


% ----- calc linear trend
p_obs = polyfit(ds_obs_m.t_al,ds_obs_m.adt_com_obs,1);
p_obs(1)*120*100 % m/month -> cm/dec

p_mod = polyfit(ds_mod_m.t_al,ds_mod_m.ssh_com_mod,1);
p_mod(1)*120*100 % m/month -> cm/dec

%% plot

figure
% [ha, pos] = tight_subplot(2,1,[.02 .06],[.2 .1],[.1 .03]);

% --------- plot monthly
ssha_obs = (ds_obs_m.adt_com_obs - mean(ds_obs_m.adt_com_obs)) *1e2; % cm
ssha_mod = (ds_mod_m.ssh_com_mod - mean(ds_mod_m.ssh_com_mod)) *1e2; 

halfwin = 6;
ssha_mod_fil = movmean(ssha_mod,[halfwin-1 halfwin]);
ssha_obs_fil = movmean(ssha_obs,[halfwin-1 halfwin]);
nt = ds_obs_m.nt; 

ixticks = [1:60:ds_obs_m.nt nt];
% axes(ha(1))
h = plot(ds_mod_m.t_al,ssha_mod,'r');
hold on;
plot(ds_obs_m.t_al,ssha_obs,'k');
hold on
plot(ds_mod_m.t_al(6:12:nt),(ssha_mod_fil(6:12:nt)),'.r','markersize',8);
hold on
plot(ds_obs_m.t_al(6:12:nt),(ssha_obs_fil(6:12:nt)),'.k','markersize',8);
grid on

% ------ plot linear trend
x_LN = ds_obs_m.t_al;
y_LN = polyval(p_obs,x_LN);
y_LN = (y_LN - mean(y_LN))*1e2;
hold on
plot(x_LN, y_LN, '--k', 'LineWidth',0.4)
% 
x_LN = ds_mod_m.t_al;
y_LN = polyval(p_mod,x_LN);
y_LN = (y_LN - mean(y_LN))*1e2;
hold on
plot(x_LN, y_LN, '--r', 'LineWidth',0.4)

% set(gca,'xtick',ds_obs_m.t_al(ixticks),'xticklabel','',...
%     'xlim',[0 ds_obs_m.t_al(end)+1],'ylim',[-1 1]*20,'ytick',-16:8:16); 
set(gca,'xtick',ds_mod_m.t_al(ixticks),'xticklabel',...
    [string(ds_mod_m.dtime_al(ixticks(1:end-1)),'yyyy'); '2023'],...
    'xlim',[0 ds_mod_m.t_al(end)+1],'ylim',[-1 1]*20,'ytick',-16:8:16); 
legend(['model'],['observations'],'NumColumns',2,'location','southeast')
ylabel('SSH anomaly [cm]')
% 
% axes(ha(2))
% plot(ds_mod_m.t_al,ssha_mod_fil,'r');
% hold on;
% plot(ds_obs_m.t_al,ssha_obs_fil,'k');
% hold on
% plot(ds_mod_m.t_al(6:12:nt),(ssha_mod_fil(6:12:nt)),'.r','markersize',8);
% hold on
% plot(ds_obs_m.t_al(6:12:nt),(ssha_obs_fil(6:12:nt)),'.k','markersize',8);
% grid on
% grid on
% set(gca,'xtick',ds_mod_m.t_al(ixticks),'xticklabel',...
%     [string(ds_mod_m.dtime_al(ixticks(1:end-1)),'yyyy'); '2023'],...
%     'xlim',[0 ds_mod_m.t_al(end)+1],'ylim',[-1 1]*8,'ytick',-8:4:8); 
% xtickangle(0)


% AddLetters2Plots(gcf, {'a)','b)'}, 'HShift', 0, 'VShift', 0, ...
%     'Direction','TopDown', 'FontWeight', 'normal')
set(gcf,'PaperPositionMode','auto');
savefnm = [homedir '/work_SL/figures/fig_ssh_obsmod_iso200_mon.png'];
% exportgraphics(gcf,savefnm,'ContentType','image','Resolution',600)


%% plot daily 
% --------- plot daily
ssha_obs = (ds_obs_d.adt_com_obs - mean(ds_obs_d.adt_com_obs)) *1e2;
ssha_mod = (ds_mod_d.ssh_com_mod - mean(ds_mod_d.ssh_com_mod)) *1e2; 

ixticks = [1:366*2:ds_mod_d.nt ds_mod_d.nt];

halfwin = 5;
ssha_mod_fil = movmean(ssha_mod,[halfwin-1 halfwin]);
ssha_obs_fil = movmean(ssha_obs,[halfwin-1 halfwin]);

figure
[ha, pos] = tight_subplot(2,1,[.02 .06],[.1 .1],[.1 .03]);

axes(ha(1))
h = plot(ds_mod_d.t_al,ssha_mod,'r');
set(h, 'Color', [h.Color, 0.6], 'LineWidth', 0.6);
hold on;
plot(ds_obs_d.t_al,ssha_obs,'k');
grid on
set(gca,'xtick',ds_mod_d.t_al(ixticks),'xticklabel','',...
    'xlim',[0 ds_mod_d.t_al(end)+1],'ylim',[-1 1]*50,'ytick',-40:20:40); 
legend(['model'],['observations'],'NumColumns',2,'location','southeast')
yl = ylabel('SSH anomaly [cm]');
% yl.Position(2) = yl.Position(2) -  0.3;

% 
axes(ha(2))
plot(ds_mod_d.t_al,ssha_mod_fil,'r', 'LineWidth', 0.6);
hold on;
plot(ds_obs_d.t_al,ssha_obs_fil,'k');
grid on
set(gca,'xtick',ds_mod_d.t_al([ixticks(1:end-1) ds_mod_d.nt]),'xticklabel',...
    [string(ds_mod_d.dtime_al(ixticks(1:end-1)),'yyyy'); 2023],...
    'xlim',[0 ds_mod_d.t_al(end)+1],'ylim',[-1 1]*25,'ytick',-20:10:20); 
ylabel('[cm]')

AddLetters2Plots(gcf, {'a)','b)'}, 'HShift', 0, 'VShift', 0, ...
    'Direction','TopDown', 'FontWeight', 'normal')

set(gcf,'PaperPositionMode','auto');
savefnm = [homedir '/work_SL/figures/fig_ssh_obsmod_iso200_day.png'];
%  exportgraphics(gcf,savefnm,'ContentType','image','Resolution',600)


