% 
% Calc the point-wise correlation btw area-mean SSH and local SSH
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
scp2 = pscx.*pscy;
onesarry = ones(size(pscx));

% times
yr_s = 2013;
[day_s, day_e, dt] = deal(1, 365*5, 1); % [d]
tunit = ['days since ' num2str(yr_s) '-01-01 12:00:00'];
t_al = day_s:dt:day_e;
nt = length(t_al);
dtime_al = cftime(t_al'-1, tunit); %[nt-1]

% data dir and var name
data_dir = '/nexsan/people/xbxu/hycom/ATLg0.08/expt_13.1/data/';
fnm_template = '131_archm.yyyy_ddd_12.a';
n2d = 18;
[varid_ssh, ~] = varnm2num_2d('srfhgt');

%% read
[ssh_t] = deal(zeros(length(jj),length(ii),nt)); 

for it = 1:nt
    %------ filename
    dtime = dtime_al(it);
    fnm = replace(fnm_template,{'yyyy','ddd'},...
        {num2str(year(dtime),'%04d'),num2str(day(dtime,'dayofyear'),'%03d')});
    folder_yrmon = strcat('tarm_', num2str(year(dtime)-1900), ...
        char('a'+month(dtime)-1), '/');
    fnm_ful = [data_dir folder_yrmon fnm];
    fprintf('Reading data from %s...\n',fnm_ful);

    %------ read 
    ssh_t(:,:,it) = sub_var2(fnm_ful,[jdm idm],n2d,varid_ssh,jj,ii)/g *1e2; %cm
end

savefnm = [homedir '/work_SL/data/ssh_xyt_Euro.mat'];
% save(savefnm,'ssh_t','dtime_al','t_al','nt','-v7.3')

%% box
% ------- box
ylims = [48 61]; % deg N
xlims = [-16 12] + 360; % deg E

% plat1d/plon1d shall not be used if one wants a strict rectangle
plat1d = plat(:,1); % westmost lat line
[~,jrec_s] = min(abs(plat1d - ylims(1))); [~,jrec_e] = min(abs(plat1d - ylims(2)));
jj_rec = jrec_s:jrec_e;
% 
plon1d = plon(1,:); % southmost lon line
[~,irec_s] = min(abs(plon1d - xlims(1))); [~,irec_e] = min(abs(plon1d - xlims(2)));
ii_rec = irec_s:irec_e;

%---- box mean ssh
fnm_sshm = [homedir '/work_SL/data/box2/sshbudget_mass_form1.mat'];
ds = load(fnm_sshm);

fnm_ssh_others = [homedir '/work_SL/data/box2/ssh_regions_isobath.mat'];
ds_iso = load(fnm_ssh_others);

%% calc corrcoef in the box
savefnm = [homedir '/work_SL/data/ssh_xyt_Euro.mat'];
load(savefnm)

% 
% Reference 1d ssh's to be correlated with
% 
% ssh_al = {ds.ssh, ds_iso.ssh_200m, ds_iso.ssh_no200m};
ssh_al = {ds.ssh, ds_iso.ssh_200m, ds_iso.ssh_no200m};

ncel = numel(ssh_al);
[ssh_al_ss, ssh_al_p, ssh_al_pp, ssh_al_de] = deal(cell(1,ncel));
halfwin = 30;
for icel = 1:ncel
    f1d = detrend(ssh_al{icel});
    f1d_fil = movmean(f1d,[halfwin halfwin]);
    [f1d_ss,~] = season(f1d_fil, dtime_al,'full');
    f1d_p = f1d_fil - f1d_ss;
    f1d_pp = f1d - f1d_fil;
    %
    ssh_al_ss{icel} = f1d_ss;
    ssh_al_p{icel} = f1d_p;
    ssh_al_pp{icel} = f1d_pp;
    ssh_al_de{icel} = f1d - f1d_ss; %= f1d_p + f1d_pp
end

% 
f1d_ref_al = ssh_al_de;
corr2d_al = cell(1,ncel);
corr2d_al(:) = {zeros(length(jj_rec),length(ii_rec))};
tic
for j = 1:size(ssh_t,1)
    display(['Doing j=',num2str(j)]);
    for i = 1:size(ssh_t,2)
        f1d_local = detrend(squeeze(ssh_t(j,i,:)));

        % de-seasonalize
        f1d_local_fil = movmean(f1d_local,[halfwin halfwin]);
        [f1d_local_ss,~] = season(f1d_local_fil, dtime_al,'full');
        f1d_local_p = f1d_local_fil - f1d_local_ss;
        f1d_local_pp = f1d_local - f1d_local_fil;
        f1d_local_de = f1d_local - f1d_local_ss;
        %
        for icel = 1:ncel
            ssh_1d = f1d_ref_al{icel};
            temp = corrcoef(f1d_local_de, ssh_1d);
            corr2d_al{icel}(j,i) = temp(2);
        end
    end
end
toc
% ~ 1200s

% savefnm = [homedir '/work_SL/data/box2/SSHcorr_local_regs_de_30d.mat'];
% save(savefnm,'corr2d*','fnm_sshm','dtime_al','t_al','nt','ylims','xlims',...
%     'jj*','ii*','jrec_*','irec_*','halfwin')

%% plot
% SSHcorr_local_regs_orig  SSHcorr_local_regs_p_5d SSHcorr_local_regs_pp_5d
savefnm = [homedir '/work_SL/data/box2/SSHcorr_local_regs_orig.mat']; % _dess
load(savefnm);
ncel = numel(corr2d_al);

titles_al = {'box','<200m','>200m'};
clims = [-1 1]*.8;
figure
ha = tight_subplot(1,3,[.01 .08],[.1 .05],[.07 .01]);
for icel = 1:ncel
    axes(ha(icel))
    plot_field_model2(corr2d_al{icel},plon,plat,'lambert','balance')
    cmocean('balance',16)
    clim(clims)
    if icel == ncel
        cb = colorbar;
        cb.Ticks = [clims(1):0.2:clims(2)];
        cb.Location = 'south';
        pos = get(cb,'Position');
        pos(1) = pos(1) - 0.3;
        pos(2) = pos(2) - 0.18;
        cb.Position = pos;
    end

    % ---- add isobath
    hold on
    m_contour(plon,plat,depth,[200 200],'-k','linewidth',2)
    % m_contour(plon,plat,depth,[1800 1800],'--k','linewidth',1.5)
    m_gshhs_l('patch',[.8 .8 .8]);
    hold on; m_plot(plon(jrec_s,ii_rec),plat(jrec_s,ii_rec),'r.','MarkerSize',2) % S line
    hold on; m_plot(plon(jrec_e,ii_rec),plat(jrec_e,ii_rec),'r.','MarkerSize',2) % N line
    hold on; m_plot(plon(jj_rec,irec_s),plat(jj_rec,irec_s),'r.','MarkerSize',2) % W line
    hold on; m_plot(plon(jj_rec,irec_e),plat(jj_rec,irec_e),'r.','MarkerSize',2) % E line

    title(titles_al{icel})
    titleHandle = get( gca ,'Title' );
    pos  = get( titleHandle , 'position' );
    pos1 = pos + [0 0.01 0] ;
    set( titleHandle , 'position' , pos1 );
end

set(gcf,'PaperPositionMode','auto');
% exportgraphics(gcf,'figures/SSHcorr_local_regs_orig.png','ContentType','image',...
%     'Resolution',600)
