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
scp2 = pscx.*pscy;

% times
yr_s = 2013;
[day_s, day_e, dt] = deal(1, 365*8+2, 1); % [d]
tunit = ['days since ' num2str(yr_s) '-01-01 12:00:00'];
t_al = day_s:dt:day_e;
nt = length(t_al);
dtime_al = cftime(t_al'-1, tunit); %[nt-1]

% dir of rho_zmean terms files
terms1_dir = [homedir '/work_SL/data/ssh_budgetterms_mass_new/'];
termsflx_dir = [homedir '/work_SL/data/lateral_massflx_Ekman_fromwind/'];

%%  the box

psc2 = pscx.*pscy; % m^2
psc2(isnan(depth)) = NaN;

% ----- opt 1: use isobath
ds_isob = load([homedir '/work_SL/data/isobath200m/ids_isobath200m.mat']);
if any(ds_isob.jj ~= jj); error('Wrong isobath indices!'); end
ids_do = ds_isob.ids_200m;
area_pcell = psc2(ids_do); % m^2
A = sum(area_pcell(:),'omitnan');

%% 
[conv_tot, conv_Ek, massdiv_tot, massdiv_Ek] = deal(zeros(nt,1));

for it = 1:nt
    %------ filename
    dtime = dtime_al(it);
    fnm1 = [terms1_dir 'terms_' num2str(year(dtime),'%04d') ...
        '_',num2str(day(dtime,'dayofyear'),'%03d'),'.mat'];
    fprintf('Reading files from %s...\n',fnm1);
    ds = load(fnm1,'rho_zmean','conv_Urho');
    fnmflx = [termsflx_dir 'terms_' num2str(year(dtime),'%04d') ...
        '_',num2str(day(dtime,'dayofyear'),'%03d'),'.mat'];
    fprintf('Reading files from %s...\n',fnmflx);
    dsflx = load(fnmflx);

    %--------------- terms averaged in the box ---------------
    %----- form 1
    rho0 = ds.rho_zmean(ids_do); % for formulation 1
    % contribution from lateral conv term [m/s]
    conv_tot(it) = 1/A * sum(ds.conv_Urho(ids_do)./rho0.*area_pcell,'all','omitnan');
    fld = -dsflx.div_uEk; %fld = filter_extreme(fld,1,99);
    conv_Ek(it) = 1/A * sum(fld(ids_do)./rho0.*area_pcell,'all','omitnan');
    
    % mass flx div summed in the region [kg/s]
    massdiv_tot(it) = -sum(ds.conv_Urho(ids_do).*area_pcell,'all','omitnan');
    massdiv_Ek(it) = sum(dsflx.div_uEk(ids_do).*area_pcell,'all','omitnan');
end

% 
conv_tot_int = cumsum(conv_tot*dt*86400)*1e2;
conv_Ek_int = cumsum(conv_Ek*dt*86400)*1e2;

savefnm = [homedir '/work_SL/data/isobath200m/massflxdiv_Ekman_fromwind_8yrs.mat'];
save(savefnm,'conv_*','massdiv_*','A');

