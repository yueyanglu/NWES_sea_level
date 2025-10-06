% calc_corr_SSH_localwind_Ldomain_scales.m 
% & plot_lagcorr_SSH_wind_areamean.m

clear
homedir = getenv('HOME');
addpath(genpath([homedir '/funcs']));
addpath(genpath([homedir '/mytoolbox']));
addpath(genpath([homedir '/work_SL']));

%%
grid_dir = '/nexsan/people/xbxu/hycom/ATLg0.08/topo/';
jj = 751:1600;
ii = 501:1400;
read_HYCOM_griddep;
kk = 1:kdm;
g = 9.806;

% times
yr_s = 2013;
[day_s, day_e, dt] = deal(1, 365*10+2, 1); % [d]
tunit = ['days since ' num2str(yr_s) '-01-01 12:00:00'];
t_al = day_s:dt:day_e;
nt = length(t_al);
dtime_al = cftime(t_al'-1, tunit); %[nt-1]

% ---- read
savefnm = [homedir '/work_SL/data_129/isobath200m/corr_localwind_sshbudget_Ldomain_scales.mat'];
ds_corr = load(savefnm);

cw = load('/home/xbxu/matlab/misc/cworld.dat');

%% plot corr maps

island = isnan(depth);

xlims_plt = [-58 14];
ylims_plt = [30 70];

clims = [-1 1]*.8;
figure
ha = tight_subplot(2,3,[.01 .06],[.05 .05],[.05 .1]);

% -------- upper 4: taux
axes(ha(1))
fplt = ds_corr.corr2taux_1yr;
fplt(island) = NaN;
hd = pcolor(plon-360,plat,fplt); hd.LineStyle = 'none';
axis square
cmocean('balance',16)
clim(clims)
hold on; contour(plon-360,plat,depth,[200 200],'-k','linewidth',1)
set(gca,'tickdir','out','linewidth',1,'xlim',xlims_plt,'ylim',ylims_plt)
title('(a) \tau_x (inter)')
% 
axes(ha(2))
fplt = ds_corr.corr2taux_intra;
fplt(island) = NaN;
hd = pcolor(plon-360,plat,fplt); hd.LineStyle = 'none';
axis square
cmocean('balance',16)
clim(clims)
hold on; contour(plon-360,plat,depth,[200 200],'-k','linewidth',1)
set(gca,'tickdir','out','linewidth',1,'xlim',xlims_plt,'ylim',ylims_plt)
title('(b) \tau_x (intra)')
% 
axes(ha(3))
fplt = ds_corr.corr2taux_hfreq;
fplt(island) = NaN;
hd = pcolor(plon-360,plat,fplt); hd.LineStyle = 'none';
axis square
cmocean('balance',16)
clim(clims)
hold on; contour(plon-360,plat,depth,[200 200],'-k','linewidth',1)
set(gca,'tickdir','out','linewidth',1,'xlim',xlims_plt,'ylim',ylims_plt)
title('(c) \tau_x (high-freq)')

% -------- lower 3: tauy
axes(ha(4))
fplt = ds_corr.corr2tauy_1yr;
fplt(island) = NaN;
hd = pcolor(plon-360,plat,fplt); hd.LineStyle = 'none';
axis square
cmocean('balance',16)
clim(clims)
hold on; contour(plon-360,plat,depth,[200 200],'-k','linewidth',1)
set(gca,'tickdir','out','linewidth',1,'xlim',xlims_plt,'ylim',ylims_plt)
title('(d) \tau_y (inter)')
% 
axes(ha(5))
fplt = ds_corr.corr2tauy_intra;
fplt(island) = NaN;
hd = pcolor(plon-360,plat,fplt); hd.LineStyle = 'none';
axis square
cmocean('balance',16)
clim(clims)
hold on; contour(plon-360,plat,depth,[200 200],'-k','linewidth',1)
set(gca,'tickdir','out','linewidth',1,'xlim',xlims_plt,'ylim',ylims_plt)
title('(e) \tau_y (intra)')
% 
axes(ha(6))
fplt = ds_corr.corr2tauy_hfreq;
fplt(island) = NaN;
hd = pcolor(plon-360,plat,fplt); hd.LineStyle = 'none';
axis square
cmocean('balance',16)
clim(clims)
hold on; contour(plon-360,plat,depth,[200 200],'-k','linewidth',1)
set(gca,'tickdir','out','linewidth',1,'xlim',xlims_plt,'ylim',ylims_plt)
title('(f) \tau_y (high-freq)')
% 
cb = colorbar;
cb.Position = [0.92 0.2 0.015 0.6];

set(gcf,'PaperPositionMode','auto');
fnm = [homedir '/work_SL/figures/fig_corr_localwind_lateral_scales.png'];
% exportgraphics(gcf,fnm,'ContentType','image','Resolution',600)

%% plot 8

island = isnan(depth);

xlims_plt = [-58 14];
ylims_plt = [30 70];

clims = [-1 1]*.8;
figure
ha = tight_subplot(2,4,[.03 .02],[.35 .05],[.05 .1]);

% -------- upper 4: taux
axes(ha(1))
fplt = ds_corr.corr2taux_1yr;
fplt(island) = NaN;
hd = pcolor(plon-360,plat,fplt); hd.LineStyle = 'none';
axis square
cmocean('balance',16)
clim(clims)
hold on; contour(plon-360,plat,depth,[200 200],'-k','linewidth',1)
set(gca,'tickdir','out','linewidth',1,'xlim',xlims_plt,'ylim',ylims_plt,'xticklabel','')
hold on; plot(cw(:,1),cw(:,2),'-k');
text(-50,67, 'a)','Fontsize',10,'FontWeight','bold','horizontalAlignment','left');
% 
axes(ha(2))
fplt = ds_corr.corr2taux_ss;
fplt(island) = NaN;
hd = pcolor(plon-360,plat,fplt); hd.LineStyle = 'none';
axis square
cmocean('balance',16)
clim(clims)
hold on; contour(plon-360,plat,depth,[200 200],'-k','linewidth',1)
set(gca,'tickdir','out','linewidth',1,'xlim',xlims_plt,'ylim',ylims_plt,...
    'xticklabel','','yticklabel','')
hold on; plot(cw(:,1),cw(:,2),'-k');
text(-50,67, 'b)','Fontsize',10,'FontWeight','bold','horizontalAlignment','left');
% 
axes(ha(3))
fplt = ds_corr.corr2taux_intra;
fplt(island) = NaN;
hd = pcolor(plon-360,plat,fplt); hd.LineStyle = 'none';
axis square
cmocean('balance',16)
clim(clims)
hold on; contour(plon-360,plat,depth,[200 200],'-k','linewidth',1)
set(gca,'tickdir','out','linewidth',1,'xlim',xlims_plt,'ylim',ylims_plt,...
    'xticklabel','','yticklabel','')
hold on; plot(cw(:,1),cw(:,2),'-k');
text(-50,67, 'c)','Fontsize',10,'FontWeight','bold','horizontalAlignment','left');
% 
axes(ha(4))
fplt = ds_corr.corr2taux_hfreq;
fplt(island) = NaN;
hd = pcolor(plon-360,plat,fplt); hd.LineStyle = 'none';
axis square
cmocean('balance',16)
clim(clims)
hold on; contour(plon-360,plat,depth,[200 200],'-k','linewidth',1)
set(gca,'tickdir','out','linewidth',1,'xlim',xlims_plt,'ylim',ylims_plt,...
    'xticklabel','','yticklabel','')
hold on; plot(cw(:,1),cw(:,2),'-k');
text(-50,67, 'd)','Fontsize',10,'FontWeight','bold','horizontalAlignment','left');


% -------- lower: tauy
axes(ha(5))
fplt = ds_corr.corr2tauy_1yr;
fplt(island) = NaN;
hd = pcolor(plon-360,plat,fplt); hd.LineStyle = 'none';
axis square
cmocean('balance',16)
clim(clims)
hold on; contour(plon-360,plat,depth,[200 200],'-k','linewidth',1)
set(gca,'tickdir','out','linewidth',1,'xlim',xlims_plt,'ylim',ylims_plt)
hold on; plot(cw(:,1),cw(:,2),'-k');
text(-50,67, 'e)','Fontsize',10,'FontWeight','bold','horizontalAlignment','left');
% 
axes(ha(6))
fplt = ds_corr.corr2tauy_ss;
fplt(island) = NaN;
hd = pcolor(plon-360,plat,fplt); hd.LineStyle = 'none';
axis square
cmocean('balance',16)
clim(clims)
hold on; contour(plon-360,plat,depth,[200 200],'-k','linewidth',1)
set(gca,'tickdir','out','linewidth',1,'xlim',xlims_plt,'ylim',ylims_plt,...
    'yticklabel','')
hold on; plot(cw(:,1),cw(:,2),'-k');
text(-50,67, 'f)','Fontsize',10,'FontWeight','bold','horizontalAlignment','left');
% 
axes(ha(7))
fplt = ds_corr.corr2tauy_intra;
fplt(island) = NaN;
hd = pcolor(plon-360,plat,fplt); hd.LineStyle = 'none';
axis square
cmocean('balance',16)
clim(clims)
hold on; contour(plon-360,plat,depth,[200 200],'-k','linewidth',1)
set(gca,'tickdir','out','linewidth',1,'xlim',xlims_plt,'ylim',ylims_plt,...
    'yticklabel','')
hold on; plot(cw(:,1),cw(:,2),'-k');
text(-50,67, 'g)','Fontsize',10,'FontWeight','bold','horizontalAlignment','left');
% 
axes(ha(8))
fplt = ds_corr.corr2tauy_hfreq;
fplt(island) = NaN;
hd = pcolor(plon-360,plat,fplt); hd.LineStyle = 'none';
axis square
cmocean('balance',16)
clim(clims)
hold on; contour(plon-360,plat,depth,[200 200],'-k','linewidth',1)
set(gca,'tickdir','out','linewidth',1,'xlim',xlims_plt,'ylim',ylims_plt,...
    'yticklabel','')
hold on; plot(cw(:,1),cw(:,2),'-k');
text(-50,67, 'h)','Fontsize',10,'FontWeight','bold','horizontalAlignment','left');
% 
cb = colorbar;
cb.Position = [0.92 0.4 0.015 0.5];


set(gcf,'PaperPositionMode','auto');
fnm = [homedir '/work_SL/figures/fig_corr_localwind_lateral_scales.png'];
% exportgraphics(gcf,fnm,'ContentType','image','Resolution',600)

%% plot time series averaged in the high-corr region

savefnm = [homedir '/work_SL/data_129/isobath200m/tau_mean_highcorr.mat'];
ds_corrmean = load(savefnm);
fnm_sshb = [homedir '/work_SL/data_129/isobath200m/sshbudget_mass_iso200m.mat'];
ds = load(fnm_sshb);

[taux_t_do, tauy_t_do] = deal(ds_corrmean.taux_t,ds_corrmean.tauy_t);
lateral = detrend(ds.lateral);

% ----- seperate scales
% 1 yr
taux1d_1yr = movmean(taux_t_do,[182 183]);
tauy1d_1yr = movmean(tauy_t_do,[182 183]);
lateral_1yr = movmean(lateral,[182 183]);
% ss
[taux1d_ss,~] = season(taux_t_do,dtime_al,'full');
[tauy1d_ss,~] = season(tauy_t_do,dtime_al,'full');
[lateral_ss,~] = season(lateral,dtime_al,'full');
taux1d_season = movmean(taux1d_ss,[44 45]);
tauy1d_season = movmean(tauy1d_ss,[44 45]);
lateral_season = movmean(lateral_ss,[44 45]);

% intra
taux1d_10d = movmean(taux_t_do,[4 5]);
tauy1d_10d = movmean(tauy_t_do,[4 5]);
lateral_10d = movmean(lateral,[4 5]);
taux1d_90d = movmean(taux_t_do,[44 45]);
tauy1d_90d = movmean(tauy_t_do,[44 45]);
lateral_90d = movmean(lateral,[44 45]);
taux1d_intra = taux1d_10d - taux1d_90d;
tauy1d_intra = tauy1d_10d - tauy1d_90d;
lateral_intra = lateral_10d - lateral_90d;
% high freq
taux1d_hfreq = taux_t_do - taux1d_10d;
tauy1d_hfreq = tauy_t_do - tauy1d_10d;
lateral_hfreq = lateral - lateral_10d;

%% 
% inter, ss, intra, high
taux_al = { taux1d_1yr, taux1d_season, taux1d_intra, taux1d_hfreq };
tauy_al = { tauy1d_1yr, tauy1d_season, tauy1d_intra, tauy1d_hfreq };
lat_al = { lateral_1yr, lateral_season, lateral_intra,lateral_hfreq };
ncel = numel(taux_al);
legends = {'a) interannual','b) seasonal','c) intra-seasonal','d) high-frequency'};
lims_al = {[-5 5], [-5 5], [-5 5], [-10 10]};
ixticks = [1:366*1:nt nt];

figure
[ha, pos] = tight_subplot(4,1,[.03 .1],[.05 .04],[.08 .05]);

for icel = 1:ncel
    axes(ha(icel))
    plot(dtime_al, normalize(taux_al{icel}),'r');
    hold on
    plot(dtime_al, normalize(tauy_al{icel}),'b');
    hold on
    plot(dtime_al, normalize(lat_al{icel}),'k');
    grid on
    if icel == 1
        legend('\tau_x', '\tau_y', 'lateral',...
            'Orientation','horizontal','location','northeast')
    end
    if icel < ncel
        set(gca,'XTickLabel','','ytick',-4:4:4)
    else
        set(gca,'xtick',dtime_al([ixticks(1:end-1) nt]),'xticklabel',...
            [string(dtime_al(ixticks(1:end-1)),'yyyy'); 2023],'ytick',-8:4:8)
    end
    temp = corrcoef(taux_al{icel},lat_al{icel});
    temp2 = corrcoef(tauy_al{icel},lat_al{icel});
    [temp(2) temp2(2)]
    set(gca,'ylim',lims_al{icel})
end

AddLetters2Plots(gcf, legends, 'HShift', 0.01, 'VShift', -0.005, ...
    'Direction', 'TopDown','FontWeight', 'normal', 'FontSize',10)

set(gcf,'PaperPositionMode','auto');
savefnm = [homedir '/work_SL/figures/fig_corr_tauxy_lateral_scales_new.png'];
exportgraphics(gcf,savefnm,'ContentType','image','Resolution',600)

