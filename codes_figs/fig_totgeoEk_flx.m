
clear
homedir = getenv('HOME');
addpath(genpath([homedir '/funcs']));
addpath(genpath([homedir '/mytoolbox']));
addpath(genpath([homedir '/work_SL']));

%% 
% ds_tot = load('data/isobath200m/sshbudget_mass_form1_iso200m.mat');
% ds_geob = load('data/isobath200m/massflxdiv_geo_bot.mat');
% ds_geot = load('data/isobath200m/massflxdiv_geo_top.mat');
% ds_Ekm = load('data/isobath200m/massflxdiv_Ekman_fromwind.mat');
% ds_Ekmbot = load('data/isobath200m/massflxdiv_Ekman_bottom.mat');

ds_tot = load([homedir '/work_SL/data_129/isobath200m/sshbudget_mass_iso200m.mat']);
% ds_geob = load(['data/isobath200m/massflxdiv_geo_bot.mat']);
ds_geot = load([homedir '/work_SL/data_129/isobath200m/massflxdiv_geo_top.mat']);
ds_Ekm = load([homedir '/work_SL/data_129/isobath200m/massflxdiv_Ekman_fromwind.mat']);
ds_Ekmbot = load([homedir '/work_SL/data_129/isobath200m/massflxdiv_Ekman_bottom.mat']);

conv_al = {ds_tot.conv*ds_Ekm.A/1e6, .5*(ds_geot.conv_geo+ds_geot.conv_geo)*ds_geot.A/1e6, ...
    ds_Ekm.conv_Ek*ds_Ekm.A/1e6, ds_Ekmbot.conv_Ek*ds_Ekmbot.A/1e6}; % Sv
strings_al = {'tot','geo t','Ek','Ek bot'};
ncel = numel(conv_al);

% times
yr_s = 2013;
[day_s, day_e, dt] = deal(1, 365*10+2, 1); % [d]
tunit = ['days since ' num2str(yr_s) '-01-01 12:00:00'];
t_al = day_s:dt:day_e;
nt = length(t_al);
dtime_al = cftime(t_al'-1, tunit); %[nt-1]

%% plot the conv 
fac = 1/1e6;
colors = {'k','r','b','m'};
lims = [-1 1]*10;
width = 0.8;
width_trans = 0.4;
ixticks = [1:366:nt];

halfwin = 5;
[conv_fil] = deal(cell(1,ncel));

for icel = 1:ncel
    conv_fil{icel} = movmean(conv_al{icel},[halfwin-1 halfwin]);
end

%% plot for paper

ixticks = [1:366:nt];

figure
subplot(211)
% tot
plot(t_al,conv_fil{1},'Color',colors{1},'LineWidth',width); hold on;
% geo
plot(t_al,conv_fil{2},'Color',colors{2},'LineWidth',width); hold on;
% Ekm combine
plot(t_al,conv_fil{3}+conv_fil{4},'Color',colors{3},'LineWidth',width); hold on;
% 
h = plot(t_al,conv_al{1},'Color',colors{1}); hold on;
set(h, 'Color', [h.Color, 0.2], 'LineWidth', width_trans);
h = plot(t_al,conv_al{2},'Color',colors{2}); hold on;
set(h, 'Color', [h.Color, 0.2], 'LineWidth', width_trans);
h = plot(t_al,conv_al{3}+conv_al{4},'Color',colors{3}); hold on;
set(h, 'Color', [h.Color, 0.2], 'LineWidth', width_trans);
grid on

legend(['tot' ],...
    ['geo' ],...
    ['Ek (surf+bot)' ],...
    'location','southeast','NumColumns',3) 
% legend(['tot=' num2str(round(mean(conv_al{1}),3))],...
%     ['geo=' num2str(round(mean(conv_al{2}),2))],...
%     ['Ek (surf+bot)=' num2str(round(mean(conv_al{3}+conv_al{4}),2))],...
%     'location','southeast','NumColumns',3) 
ylabel('Sv')
set(gca,'xtick',t_al(ixticks),'xticklabel',[string(dtime_al(ixticks),'yyyy')],...
    'xlim',[0 t_al(end)],'ylim',lims); 
corr = corrcoef(conv_fil{2}, conv_fil{3}+conv_fil{4});
% title(['CORR(geo, surf+bot Ekm) = ', num2str(corr(2),'%3.2f')])

subplot(212)
% Ekm 
plot(t_al,conv_fil{3},'Color',colors{3},'LineWidth',width); hold on;
% 
plot(t_al,conv_fil{4},'Color',colors{4},'LineWidth',width); hold on;
h = plot(t_al,conv_al{3},'Color',colors{3}); hold on;
set(h, 'Color', [h.Color, 0.2], 'LineWidth', width_trans);
h = plot(t_al,conv_al{4},'Color',colors{4}); hold on;
set(h, 'Color', [h.Color, 0.2], 'LineWidth', width_trans);
grid on
legend(['surf Ek' ],...
    ['bot Ek'],...
    'location','southeast','NumColumns',2) 
% legend(['surf Ek=' num2str(round(mean(conv_fil{3}),2))],...
%     ['bot Ek=' num2str(round(mean(conv_fil{4}),2))],...
%     'location','southeast','NumColumns',2) 
ylabel('Sv')
set(gca,'xtick',t_al(ixticks),'xticklabel',[string(dtime_al(ixticks),'yyyy')],...
    'xlim',[0 t_al(end)],'ylim',lims); 

AddLetters2Plots(gcf, {'a)','b)'}, 'HShift', 0, 'VShift', -.06, ...
    'FontWeight', 'normal')


set(gcf,'PaperPositionMode','auto');
savefnm = [homedir '/work_SL/figures/fig_conv_iso200_geoEktot_8yrs.png'];
% exportgraphics(gcf,savefnm,'ContentType','image',...
%     'Resolution',600)

%% plot new

ixticks = [1:366:nt nt];

thd = tiledlayout(2,2,'TileSpacing','Compact','Padding','compact');
nexttile([1 2])
% tot
plot(t_al,conv_fil{1},'Color',colors{1},'LineWidth',width); hold on;
% geo
plot(t_al,conv_fil{2},'Color',colors{2},'LineWidth',width); hold on;
% Ekm combine
plot(t_al,conv_fil{3}+conv_fil{4},'Color',colors{3},'LineWidth',width); hold on;
% 
h = plot(t_al,conv_al{1},'Color',colors{1}); hold on;
set(h, 'Color', [h.Color, 0.2], 'LineWidth', width_trans);
h = plot(t_al,conv_al{2},'Color',colors{2}); hold on;
set(h, 'Color', [h.Color, 0.2], 'LineWidth', width_trans);
h = plot(t_al,conv_al{3}+conv_al{4},'Color',colors{3}); hold on;
set(h, 'Color', [h.Color, 0.2], 'LineWidth', width_trans);
grid on

legend(['total' ],...
    ['geostrophic' ],...
    ['Ekman (surface+bottom)' ],...
    'location','southeast','NumColumns',3) 
ylabel('Sv')
set(gca,'xtick',t_al(ixticks),'xticklabel',[string(dtime_al(ixticks(1:end-1)),'yyyy'); '2023'],...
    'xlim',[0 nt],'ylim',lims); 
corr = corrcoef(conv_fil{2}, conv_fil{3}+conv_fil{4});

% ------- plot scatter
% subplot(212)
nexttile
fx = conv_al{2}; % geo
fy = conv_al{3} + conv_al{4}; % Ekman, surf+bot
fx1d = fx(:);
fy1d = fy(:);
plot(fx1d, fy1d, '.','HandleVisibility','off')
set(gca,'xlim',[-10 10],'xtick',-10:5:10,'ylim',[-10 10])
grid on
xlabel('geostrophic (Sv)')
ylabel('Ekman, surf.+bot. (Sv)')

mdl = polyfitn(fx1d, fy1d, 1);
R = corrcoef(fx1d, fy1d);
Xedges = -10:10;
fy_fit = polyval(mdl.Coefficients, Xedges);
hold on 
% axis square
plot(Xedges, fy_fit)
legend(['slope = ' num2str(mdl.Coefficients(1),'%4.1f'), ...
    newline, 'corr = ' num2str(R(2),'%4.2f')])

% ------- plot
nexttile
% fx = conv_al{2}; % geo
% fy = conv_al{3} + conv_al{4}; % Ekman, surf+bot
fx = conv_fil{2}; % geo
fy = conv_fil{3} + conv_fil{4}; % Ekman, surf+bot
fx1d = fx(:);
fy1d = fy(:);
plot(fx1d, fy1d, '.','HandleVisibility','off')
% set(gca,'xlim',[-15 15],'xtick',-15:5:15,'ylim',[-15 15],'yticklabel','')
set(gca,'xlim',[-10 10],'xtick',-10:5:10,'ylim',[-10 10],'yticklabel','')

grid on
xlabel('geostrophic (Sv)')
% ylabel('Ekman, surface+bottom (Sv)')

mdl = polyfitn(fx1d, fy1d, 1);
Xedges = -10:10;
fy_fit = polyval(mdl.Coefficients, Xedges);
R = corrcoef(fx1d, fy1d);

hold on 
% axis square
plot(Xedges, fy_fit)
legend(['slope = ' num2str(mdl.Coefficients(1),'%4.1f'), ...
    newline, 'corr = ' num2str(R(2),'%4.2f')])

AddLetters2Plots(gcf, {'a)','b)','c)'}, 'HShift', 0.0, 'VShift', 0, ...
    'FontWeight', 'normal', 'Location', 'NorthWest')

set(gcf,'PaperPositionMode','auto');
savefnm = [homedir '/work_SL/figures/fig_conv_iso200_geoEktot.png'];
% exportgraphics(gcf,savefnm,'ContentType','image','Resolution',600)

