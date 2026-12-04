function [scenario, meta] = random_g1_scenario(n, seed, cfg)
%RANDOM_G1_SCENARIO Random G1 scenario for the survey of Figure 5.
%   [S,META] = RANDOM_G1_SCENARIO(N,SEED,CFG) draws, with the random stream seeded by SEED:
%     shape parameters nu_i      log-uniform in cfg.random.nu_range ([0.5, 100])
%     SCNR spread (dB)           U[0, cfg.random.spread_max_db]; station offsets are the
%                                spread times uniform numbers rescaled to [0,1], so the
%                                strongest station has offset 0 dB and the weakest -spread
%     rho0                       U[cfg.random.rho0_range]; rho1 is U[cfg.random.rho1_min, rho0]
%   R0 and R1 are equicorrelated (G1) with the off-diagonal entries rho0 and rho1. The CNR is
%   cfg.random.cnr_linear and the false-alarm level cfg.random.alpha. The strongest-station SCNR
%   is set to cfg.random.start_db and is varied by the caller. The random stream of the
%   caller is restored.

    validateattributes(n,{'numeric'},{'scalar','integer','>=',2});
    r = cfg.random;
    callerState = rng;
    restoreCaller = onCleanup(@() rng(callerState)); %#ok<NASGU>
    rng(double(seed),'twister');
    logRange = log(r.nu_range);
    nu = exp(logRange(1) + (logRange(2)-logRange(1))*rand(1,n));
    spread = r.spread_max_db*rand;
    u = rand(1,n);
    u = (u-min(u))/(max(u)-min(u));
    offsets = -spread*u;
    rho0 = r.rho0_range(1) + (r.rho0_range(2)-r.rho0_range(1))*rand;
    rho1 = r.rho1_min + (rho0-r.rho1_min)*rand;
    equi = @(rho) (1-rho)*eye(n) + rho*ones(n);
    scenario = struct('scenario',sprintf('R%d_%d',n,seed),'structure','G1','n',n, ...
        'nu',nu,'offsets_db',offsets,'scnr_ref_db',r.start_db, ...
        'cnr_linear',r.cnr_linear,'R0',equi(rho0),'R1',equi(rho1),'alpha',r.alpha);
    scenario.scnr = 10.^((scenario.scnr_ref_db + scenario.offsets_db)/10);
    meta = struct('rho0',rho0,'rho1',rho1,'spread_db',spread,'seed',seed);
end
