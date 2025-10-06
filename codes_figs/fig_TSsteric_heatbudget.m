% plot_ssh_budget_form1.m and calc_Th_budget_box_fromterms.m
% 
% 
clear
homedir = getenv('HOME');
addpath(genpath([homedir '/funcs']));
addpath(genpath([homedir '/mytoolbox']));
addpath(genpath([homedir '/work_SL']));

%% 
% fnm = [homedir '/work_SL/data/isobath200m/sshbudget_mass_form1_iso200m.mat']; % orig ssh
% fnm = [homedir '/work_SL/data/isobath200m/sshbudget_mass_iso200m_8yrs.mat']; % orig ssh
fnm = [homedir '/work_SL/data_129/isobath200m/sshbudget_mass_iso200m.mat'];
% fnm = [homedir '/work_SL/data/isobath200m/sshbudget_mass_iso200m_oldhalo.mat'];
ds = load(fnm);

savenm = [homedir '/work_SL/data_129/isobath200m/Th_budget.mat']; 
ds_th = load(savenm);

t_al = ds.t_al;
dtime_al = ds.dtime_al;
nt = ds.nt;
steric = detrend(ds.steric);
stericS = detrend(ds.stericS);
stericT = detrend(ds.stericT);

res = ds_th.dThdt_int - ds_th.lateral - ds_th.surf_int;
% res = ds_th.dThdt_int - ds_th.lateral - ds_th.surf_int - ds_th.diffus_int;

%% plot

ixticks = [1:732:nt nt];

figure
[ha, pos] = tight_subplot(2,1,[.02 .06],[.1 .1],[.1 .03]);

axes(ha(1))
plot(t_al,steric,'r','LineWidth',.8)
hold on
plot(t_al,stericT,'r--','LineWidth',.8);
hold on
plot(t_al,stericS,'color',[0.9290 0.6940 0.1250],'LineWidth',.8)
grid on
% axis square
ylabel('SSH (cm)')
set(gca,'xtick',t_al(ixticks),'xticklabel','',...
    'xlim',[0 t_al(end)],'ylim',[-1 1]*5); 
legend('steric','thermosteric','halosteric',...
    'location','northwest','NumColumns',3)

axes(ha(2))
plot(t_al,ds_th.dThdt_int,'r','LineWidth',0.8)
hold on
plot(t_al,ds_th.lateral,'r-.','LineWidth',0.8)
hold on
plot(t_al,ds_th.surf_int,'r--','LineWidth',0.8)
hold on
plot(t_al,ds_th.diffus_int,'m:','LineWidth',0.8)
hold on
plot(t_al,res,'g','LineWidth',.6);
% axis square
grid on
ylabel('temperature (\circC)')
set(gca,'xtick',t_al(ixticks),'xticklabel',[string(dtime_al(ixticks(1:end-1)),'yyyy'); 2023],...
    'xlim',[0 t_al(end)],'ylim',[-1 1]*17); 
legend('mean T','lateral','surf','diffus.','res',...
    'location','northwest','NumColumns',3)

AddLetters2Plots(gcf, {'a)','b)'}, 'HShift', 0.02, 'VShift', -.07, ...
    'Direction','TopDown',...
    'FontWeight', 'normal', 'Location', 'SouthWest')

set(gcf,'PaperPositionMode','auto');
savefnm = [homedir '/work_SL/figures/fig_steric_heatbudget_iso200m.png'];
% exportgraphics(gcf,savefnm,'ContentType','image','Resolution',600)

