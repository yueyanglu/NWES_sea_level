% 
clear
homedir = getenv('HOME');
addpath(genpath([homedir '/funcs']));
addpath(genpath([homedir '/mytoolbox']));
addpath(genpath([homedir '/work_SL']));

%% read grid and depth
grid_dir = '/nexsan/people/xbxu/hycom/ATLg0.08/topo/';
jj = 951:1500;
ii = 901:1400;
read_HYCOM_griddep;
kk = 1:kdm;
g = 9.806;
plon = plon - 360; % deg E [-180, 180]

cw = load('/home/xbxu/matlab/misc/cworld.dat');

ds_obs = load([homedir '/work_SL/data_129/tstats_sshke_obsv.mat']);
ds_mod = load([homedir '/work_SL/data_129/sshuvgeo_aver10d_7x7/tstats_sshke.mat']);

ja = ds_mod.ja;
ia = ds_mod.ia;
plon_mod = plon(ja,ia);
plat_mod = plat(ja,ia);

%% new 4 plots 
xlims_plt = [-25 14];
ylims_plt = [43 65];

clims = [0 20];
ufact = 0.2;
start = 1;

x1 = 0.05; y1 = 0.54; w1 = 0.4; h1 = .42;
x2 = x1+w1+0.03; y2 = y1; w2 = w1; h2 = h1;
x3 = x1; y3 = 0.08; w3 = w1; h3 = h1;
x4 = x2; y4 = y3; w4 = w1; h4 = h1;

pos1 = [x1 y1 w1 h1];
pos2 = [x2 y2 w2 h2];
pos3 = [x3 y3 w3 h3];
pos4 = [x4 y4 w4 h4];

figure

[ump,vmp] = uv2p_hycom(ds_obs.u_mdt, ds_obs.v_mdt);
uvb = (ump+1i*vmp)*100;
v = abs(uvb); vmax = 20;
u1 = uvb; u1(v>vmax)=uvb(v>vmax)*vmax./v(v>vmax); u1(v<=vmax)=nan;
u2 = uvb; u2(v>vmax)=nan;

[nj, ni] = size(ump);
[jp,ip] = deal(1:6:nj, 1:6:ni);

subplot('Position',pos1);
pcolor(ds_obs.lon_obs,ds_obs.lat_obs,abs(uvb)); shading flat
% axis square
cmocean('speed',10)
caxis(clims);
hold on; arrows(ds_obs.lon_obs(jp,ip),ds_obs.lat_obs(jp,ip),u2(jp,ip),ufact,ones(1,3)*0.3,0.5,start);
hold on; arrows(ds_obs.lon_obs(jp,ip),ds_obs.lat_obs(jp,ip),u1(jp,ip),ufact,ones(1,3)*0.3,1,start);
hold on; contour(plon,plat,depth,[200 200],'-k','linewidth',1)
hold on; plot(cw(:,1),cw(:,2),'-k');

set(gca,'xlim',xlims_plt,'ylim',ylims_plt,'tickdir','out','xticklabel','')
% add ref vec
hold on;
arrows(2.0,48, vmax, ufact, ones(1,3)*0.3,1.0,start);
text(5,48, [num2str(vmax) ' cm/s'],'Fontsize',8,'horizontalAlignment','left');
text(5,46, '(a)','Fontsize',12,'horizontalAlignment','left');

% ---------- model
[ump,vmp] = uv2p_hycom(ds_mod.ugeo_tm, ds_mod.vgeo_tm);
uvb = (ump+1i*vmp)*100;
v = abs(uvb); 
u1 = uvb; u1(v>vmax)=uvb(v>vmax)*vmax./v(v>vmax); u1(v<=vmax)=nan;
u2 = uvb; u2(v>vmax)=nan;
[jp,ip] = deal(1:4:size(ump,1), 1:4:size(ump,2));

subplot('Position',pos2);
pcolor(plon(ja,ia),plat(ja,ia),abs(uvb)); shading flat
set(gca,'xlim',xlims_plt,'ylim',ylims_plt,'tickdir','out','xticklabel','','yticklabel','')
% axis square
cmocean('speed',10)
cb = colorbar;
cb.Title.String = 'cm/s';
cb.Position = [x2+w1+0.03    y1    0.02  h1-0.03];
caxis(clims);
hold on
contour(plon,plat,depth,[200 200],'-k','linewidth',1)
hold on; plot(cw(:,1),cw(:,2),'-k');
hold on; arrows(plon_mod(jp,ip),plat_mod(jp,ip),u2(jp,ip),ufact,ones(1,3)*0.3,0.5,start);
hold on; arrows(plon_mod(jp,ip),plat_mod(jp,ip),u1(jp,ip),ufact,ones(1,3)*0.3,1,start);
hold on;
arrows(2.0,48, vmax, ufact, ones(1,3)*0.3,1.0,start);
text(5,48, [num2str(vmax) ' cm/s'],'Fontsize',8,'horizontalAlignment','left');
text(5,46, '(b)','Fontsize',12,'horizontalAlignment','left');

% ----------- eke
clims = [0 2e2];
fac = 1e4;% m2/s2 -> cm2/s2

subplot('Position',pos3);
pcolor(ds_obs.lon_obs,ds_obs.lat_obs,ds_obs.eke*fac); shading flat
% axis square
cmocean('speed',20)
caxis(clims);
hold on; contour(plon,plat,depth,[200 200],'-k','linewidth',1)
hold on; plot(cw(:,1),cw(:,2),'-k');

set(gca,'xlim',xlims_plt,'ylim',ylims_plt,'tickdir','out')
text(5,46, '(c)','Fontsize',12,'horizontalAlignment','left');

subplot('Position',pos4);
pcolor(plon(ja,ia),plat(ja,ia),ds_mod.eke*fac); shading flat
% axis square
set(gca,'xlim',xlims_plt,'ylim',ylims_plt,'tickdir','out','yticklabel','')
cmocean('speed',20)
cb = colorbar;
cb.Title.String = 'cm^2/s^2';
cb.Position = [x2+w1+0.03    y4    0.02  h1-0.03];
caxis(clims);
hold on
contour(plon,plat,depth,[200 200],'-k','linewidth',1)
hold on; plot(cw(:,1),cw(:,2),'-k');
% title('(d)')
text(5,46, '(d)','Fontsize',12,'horizontalAlignment','left');

set(gcf,'PaperPositionMode','auto');
savefnm = [homedir '/work_SL/figures/fig_tmgeovel_modobs_new.png'];
% exportgraphics(gcf,savefnm,'ContentType','image','Resolution',600)
