% 
% Copied from plot_ssh_budget_form1.m, data is prepared by calc_sshbudget_isobath.m 
% 
clear
homedir = getenv('HOME');
addpath(genpath([homedir '/funcs']));
addpath(genpath([homedir '/mytoolbox']));
addpath(genpath([homedir '/work_SL']));

%%
ifdetrend = 1;
% fnm = [homedir '/work_SL/data/isobath200m/sshbudget_mass_form1_iso200m.mat']; % orig ssh
% fnm = [homedir '/work_SL/data/isobath200m/sshbudget_mass_iso200m_8yrs.mat']; % orig ssh
% fnm = [homedir '/work_SL/data/isobath200m/sshbudget_mass_iso200m_8yrs_oldhalo.mat'];
% fnm = [homedir '/work_SL/data_129/isobath200m/sshbudget_mass_iso200m.mat'];
fnm = [homedir '/work_SL/data_129/isobath200m/sshbudget_mass_iso200m.mat'];
fnm = [homedir '/work_SL/data_129/isobath200m/sshbudget_mass_iso200m_W.mat'];

ds = load(fnm);
t_al = ds.t_al;
dtime_al = ds.dtime_al;
nt = ds.nt;

% ----- calc anomaly and detrend the ssh
% ssh = ds.ssh_re - 1*ds.ssh_re(1);
ssh = ds.ssh - 0*ds.ssh(1);
lateral = ds.lateral - 0*ds.lateral(1);
steric = ds.steric - 0*ds.steric(1);

if ifdetrend
    ssh = detrend(ssh);  %    [a,b] = trend(x);
    lateral = detrend(lateral);
    steric = detrend(steric);
end
res = ssh - lateral - steric;

% rms_ssh = rms(ssh);
% rms_lateral = rms(lateral);
% rms_steric = rms(steric);

% ---- some stats
s = 1 - var(ssh - lateral) / var(ssh)
s = 1 - var(ssh - steric) / var(ssh)
s = 1 - var(ssh - res) / var(ssh)

%% plot filtered

% ---- filter
halfwin = 5;
ssh_fil = movmean(ssh,[halfwin halfwin]);
lateral_fil = movmean(lateral,[halfwin halfwin]);
steric_fil = movmean(steric,[halfwin halfwin]);
res_fil = ssh_fil - lateral_fil - steric_fil;

rms_ssh = rms((ssh_fil));
rms_lateral = rms((lateral_fil));
rms_steric = rms((steric_fil));
rms_res = rms((res_fil));

ixticks = [1:366*2:nt nt];
% ixticks = [find(dtime_al == "2021-01-01"):366:nt nt];

% --------
figure%('units','inch','position',[0,0,3.3,2*3.3/3])
h = plot(t_al,ssh_fil,'k','LineWidth',.8);
set(h, 'Color', [h.Color, 0.4]);
hold on
plot(t_al,lateral_fil,'b','LineWidth',.8)
hold on
plot(t_al,steric_fil,'r','LineWidth',.8)
hold on
h = plot(t_al,res_fil,'-g','LineWidth',.6);
set(h, 'Color', [h.Color, 0.25]);
% 
grid on
ylabel('cm')
set(gca,'xtick',t_al(ixticks),'xticklabel',[string(dtime_al(ixticks(1:end-1)),'yyyy'); 2023],...
    'xlim',[t_al(1)-1 t_al(end)],'ylim',[-1 1]*25); 
legend(['ssha, RMS=' num2str(rms_ssh,'%2.2f')],...
    ['lateral, RMS=' num2str(rms_lateral,'%2.2f')],...
    ['steric, RMS=' num2str(rms_steric,'%2.2f')],...
    ['res, RMS=' num2str(rms_res,'%2.2f')],...
    'location','southeast','NumColumns',2,'fontsize',8)
% title('contributions to ssh change','fontsize',12)

% 
set(gcf,'PaperPositionMode','auto');
savefnm = [homedir '/work_SL/figures/fig_sshbudget_day.png'];
% exportgraphics(gcf,savefnm,'ContentType','image','Resolution',600)

%% calc freq spectrum

ft_al = {ssh, lateral, steric};
% ft_al = {ssh_fil, lateral_fil, steric_fil};

% -----
ncel = numel(ft_al);
spec_al = cell(1,ncel);

% Sample rate. # of samples per unit time [s]
dt = 1;
fs = 1/dt/86400;
% # of FFT points used to calculate the PSD estimate
nfft = nt;

% ---- 
for icel = 1:ncel
    f1d = ft_al{icel};
    f1d_ss = season(f1d, dtime_al,'full');
%     f1da = f1d - f1d_ss; 
    f1da = f1d;

    % freq spectrum [NFFT/2, 1]
    f1da(f1da==0 | isnan(f1da)) = [];
    [spec_al{icel}, freq] = pwelch(f1da,hann(length(f1da)),[],nfft,fs,'onesided','psd');
end

% freq [cyc / s] to [cyc / d]
freq = freq * 86400;

%% plot
titles_al = {'ssh','lateral','steric'};

xlim = [5e-4 1e0];
ylim = [1e0 1e10];

figure
for icel = 1:ncel
    a1 = subplot(2,2,icel);
    plot(freq,spec_al{icel},'r','LineWidth',0.6);
    set(a1,'XScale','log','YScale','log','XGrid','on','XMinorGrid','on','XMinorTick','on',...
        'YGrid','on','YMinorGrid','off','YMinorTick','on')
    a1.XLabel.String = 'day^{-1}';
    a1.YLabel.String = 'cm^2 / day^{-1}';
    xt = get(a1,'XTick');
    a1.XLim = xlim;
    if icel == 3
        a1.YLim = [1e-4 1e10];
    else
        a1.YLim = ylim;
    end
    
    title(titles_al{icel})
    
    %--- vertical line
    xv = 1/(365);
    vline(xv,'k--')

%     % --------- another x labels for period
%     xticklabels2 = 1./xt;
%     a2 = axes('Position', get(a1, 'Position'),'Color', 'none');
%     a2.XScale = 'log';
%     a2.YScale = 'log';
%     set(a2, 'XAxisLocation', 'top', 'YAxisLocation','Right');
%     set(a2,'Ytick',[]);
%     set(a2,'YLim',ylim);
%     set(a2,'XAxisLocation','top')
%     set(a2,'XLim',xlim,'XTick',xt,'XTickLabel',xticklabels2)
%     a2.XLabel.String = '[d]';
end

set(gcf,'PaperPositionMode','auto');
% exportgraphics(gcf,'figures/spectra_sshbudget.png',...
%     'ContentType','image','Resolution',600)

%% plot in one fig
colors = {'k','b','r'};
linewd = {1, .6, .6};

figure
% subplot(211)
tiledlayout(2,1, 'Padding', 'none', 'TileSpacing', 'compact'); 
nexttile
h = plot(t_al,ssh_fil,'k','LineWidth',.8);
set(h, 'Color', [h.Color, 0.4]);
hold on
plot(t_al,lateral_fil,'b','LineWidth',.8)
hold on
plot(t_al,steric_fil,'r','LineWidth',.8)
hold on
h = plot(t_al,res_fil,'-g','LineWidth',.6);
set(h, 'Color', [h.Color, 0.25]);
% 
grid on
ylabel('cm')
set(gca,'xtick',t_al(ixticks),'xticklabel',[string(dtime_al(ixticks(1:end-1)),'yyyy'); 2023],...
    'xlim',[t_al(1)-1 t_al(end)],'ylim',[-1 1]*25); 
legend(['ssh, RMS=' num2str(rms_ssh,'%2.2f')],...
    ['lateral, RMS=' num2str(rms_lateral,'%2.2f')],...
    ['steric, RMS=' num2str(rms_steric,'%2.2f')],...
    ['res, RMS=' num2str(rms_res,'%2.2f')],...
    'location','southeast','NumColumns',2,'fontsize',8)


% subplot(212)
nexttile
for icel = 1:ncel
    hold on
    plot(freq,spec_al{icel},colors{icel},'LineWidth',linewd{icel});
    a1 = gca;
    set(a1,'XScale','log','YScale','log','XGrid','on','XMinorGrid','on','XMinorTick','on',...
        'YGrid','on','YMinorGrid','off','YMinorTick','on')
    a1.XLabel.String = 'day^{-1}';
    a1.YLabel.String = 'cm^2 / day^{-1}';
    xt = get(a1,'XTick');
    a1.XLim = xlim;
    if icel == 3
        a1.YLim = [1e-4 1e10];
%         a1.YLim = [1e-6 1e10];
    else
        a1.YLim = ylim;
    end

%     title(titles_al{icel})

end
%--- vertical line
xv = 1/(365);
vline(xv,'k--')
legend(titles_al,'location','southwest')


AddLetters2Plots(gcf, {'a)','b)'}, 'HShift', -0.06, 'VShift', .0, ...
    'Direction','TopDown',...
    'FontWeight', 'normal', 'Location', 'NorthEast')

set(gcf,'PaperPositionMode','auto');
savefnm = [homedir '/work_SL/figures/fig_sshbudget_and_spec.png'];
% exportgraphics(gcf,savefnm,'ContentType','image','Resolution',600)
