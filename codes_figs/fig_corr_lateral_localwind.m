% calc_corr_SSH_localwind_Ldomain.m & plot_lagcorr_SSH_wind_areamean.m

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
savefnm = [homedir '/work_SL/data_129/isobath200m/corr_localwind_sshb_Ldomain.mat'];
ds_corr = load(savefnm);

cw = load('/home/xbxu/matlab/misc/cworld.dat');

%% plot for paper (no time series)

xlims_plt = [-58 14];
ylims_plt = [30 70];
clims = [-1 1]*.8;

figure
[ha, pos] = tight_subplot(1,2,[.05 .04],[.08 .05],[.06 .1]);
axes(ha(1))
fplt = ds_corr.corr2taux_al{2};
hd = pcolor(plon-360,plat,fplt); hd.LineStyle = 'none';
axis square
cmocean('balance',16)
clim(clims)
hold on; contour(plon-360,plat,fplt,[0.4 0.4],'-m','linewidth',1)
hold on; contour(plon-360,plat,depth,[200 200],'-k','linewidth',1)
set(gca,'tickdir','out','linewidth',1,'xlim',xlims_plt,'ylim',ylims_plt)
hold on; plot(cw(:,1),cw(:,2),'-k');
text(-50,67, 'a)','Fontsize',14,'FontWeight','bold','horizontalAlignment','left');

axes(ha(2))
fplt = ds_corr.corr2tauy_al{2};
hd = pcolor(plon-360,plat,fplt); hd.LineStyle = 'none';
axis square
cmocean('balance',16)
clim(clims)
cb = colorbar;
cb.Ticks = [clims(1):0.2:clims(2)];
cb.Position = [0.92    0.25    0.02    0.53];
hold on; contour(plon-360,plat,fplt,[0.4 0.4],'-m','linewidth',1)
hold on; contour(plon-360,plat,depth,[200 200],'-k','linewidth',1)
set(gca,'tickdir','out','linewidth',1,'xlim',xlims_plt,'ylim',ylims_plt,'yticklabel','')
hold on; plot(cw(:,1),cw(:,2),'-k');
text(-50,67, 'b)','Fontsize',14,'FontWeight','bold','horizontalAlignment','left');

% AddLetters2Plots(gcf, {'a)','b)'}, 'HShift', 0.0, 'VShift', 0, ...
%     'FontWeight', 'normal', 'Location', 'SouthEast')

set(gcf,'PaperPositionMode','auto');
fnm = [homedir '/work_SL/figures/fig_corr_localwindtauxy_iso200.png'];
% exportgraphics(gcf,fnm,'ContentType','image','Resolution',600)


