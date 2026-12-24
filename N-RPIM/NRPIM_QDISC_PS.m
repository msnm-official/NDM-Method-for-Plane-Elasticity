% ========================================================================
% NRPIM_QDISC_PS.m
% N-RPIM + EXACT NURBS : 2-D PLANE-STRESS STANDALONE BENCHMARK
% Case    : Quarter Disc 1-Patch / Constant Strain
% Family  : v0 15-case benchmark repeat
%
% Numerical core
%   - MQ-RPIM field approximation
%   - exact NURBS geometry for curved domains
%   - Galerkin area integration in physical space
%   - displacement ordering [U1...Un V1...Vn]^T
%   - requested ng=5 with automatic Gauss/rank safeguard
%   - direct partitioned essential-boundary solution
%
% Teaching / plotting policy
%   - all routines are contained in this single file
%   - physical domain boundaries are always shown
%   - no FEM-like node-to-node mesh is displayed
%   - contours use direct RPIM field evaluation and colormap jet
%   - field nodes, Gauss points and NURBS control points are separate layers
%
% Physical benchmark inputs follow the Q8 reference registry.  The Q8
% integration order itself is NOT inherited; this MQ-NRPIM branch starts
% from ng=5 and increases it automatically if the free stiffness system is
% under-integrated.
% ========================================================================

clc; clear; close all;

%% ========================================================================
%  1. CASE INPUTS
% ========================================================================
cfg.case_id   = '3a';
cfg.title     = 'Quarter Disc 1-Patch / Constant Strain';
cfg.family    = 'qdisc1';
cfg.case_kind = 'constant';

% MQ-NRPIM defaults used consistently across the 15-case family.
cfg.N       = 11;   %number of RPIM points per parametric direction
cfg.ng_req  = 60;
cfg.qMQ     = 2.10;
cfg.alpha_c = 0.10;
cfg.pd      = 3;


%% Plotting parameters
% Plot / verification resolution only; these values do not define the field.
cfg.nplot = 61;
cfg.nbd   = 161;

cfg.axis_fontsize     = 14;
cfg.colorbar_fontsize = 14;
cfg.label_fontsize    = 16;
cfg.title_fontsize    = 16;

% Physical benchmark data for THIS case.
cfg.R=1.0; cfg.E=1.0e6; cfg.nu=0.30; cfg.thick=1.0;

% Exact patch-test strains.
cfg.eps_const = [0.1; -0.03; 0.0];
cfg.eps_shear = [0.0; 0.0; 1.0e-3];

% Plane-stress constitutive matrix.
D = cfg.E/(1-cfg.nu^2)*[ ...
    1,      cfg.nu, 0; ...
    cfg.nu, 1,      0; ...
    0,      0,      (1-cfg.nu)/2 ];

fprintf('\n========================================================================\n');
fprintf(' NRPIM v0 PLANE-STRESS BENCHMARK %s\n',upper(cfg.case_id));
fprintf(' %s\n',cfg.title);
fprintf('========================================================================\n');
fprintf('Case kind              : %s\n',cfg.case_kind);
fprintf('Material               : E=%.6e, nu=%.3f, thick=%.6g\n', ...
    cfg.E,cfg.nu,cfg.thick);
fprintf('MQ parameters          : qMQ=%.2f, alpha_c=%.2f\n', ...
    cfg.qMQ,cfg.alpha_c);
fprintf('Requested N / ng       : %d / %d\n\n',cfg.N,cfg.ng_req);

%% ========================================================================
%  2. EXACT GEOMETRY + MQ-RPIM FIELD NODES
% ========================================================================
M = buildModel(cfg);
M.idu = (1:M.nn)';
M.idv = M.nn+(1:M.nn)';
M.ndof = 2*M.nn;

% Essential DOFs are identified BEFORE integration so the Gauss safeguard
% uses the actual free-system size rather than only the total NDOF.
[U0,fixD] = essentialBC(M,cfg,D);
allD = (1:M.ndof)';
freeD = setdiff(allD,fixD);
nfree = numel(freeD);

fprintf('Geometry patches       : %d\n',M.npatch);
fprintf('Unique field nodes     : %d\n',M.nn);
fprintf('NDOF / fixed / free    : %d / %d / %d\n', ...
    M.ndof,numel(fixD),nfree);
fprintf('RPIM characteristic dc : %.6e\n\n',M.dc);

%% ========================================================================
%  3. AUTOMATIC GAUSS / RANK SAFEGUARD + DOMAIN ASSEMBLY
% ========================================================================
% A plane-stress Gauss point supplies at most three independent strain
% equations.  For npatch fully integrated geometry patches,
%
%       rank(K) <= 3*npatch*ng^2.
%
% The bound is only a necessary condition, so a 25%% safety margin is used.
ng0 = cfg.ng_req;
ngRank = ceil(sqrt(nfree/max(3*M.npatch,1)));
ng = max(ng0,ceil(1.25*ngRank));

if ng > ng0
    fprintf(['Gauss safeguard        : requested ng=%d is too low for %d free DOFs; ' ...
             'starting with ng=%d\n'],ng0,nfree,ng);
end

rcKmin = 1e-14;
maxTry = 5;
tryNo = 0;


while true
    tryNo = tryNo+1;
    assembly_clock = tic;
    [K,Fbody,gp,audit,appBody] = assembleDomain(M,cfg,D,ng);
    Kff = K(freeD,freeD);
    rkK = rank(Kff);
    rcK = rcond(Kff);
    
    assembly_domain_time=toc(assembly_clock);
    
    if rkK == nfree && rcK >= rcKmin
        break
    end

    if tryNo >= maxTry
        error([ ...
            'Unsafe free stiffness system after automatic integration refinement.\n' ...
            'ng=%d, rank(Kff)=%d/%d, rcond(Kff)=%.3e.\n' ...
            'The run stops before solving so meaningless post-processing is avoided.\n' ...
            'Check field conditioning/topology before introducing any correction.'], ...
            ng,rkK,nfree,rcK);
    end

    ngOld = ng;
    ng = ng+2;
    fprintf(['Integration retry       : ng %d -> %d, rank(Kff)=%d/%d, ' ...
             'rcond=%.3e\n'],ngOld,ng,rkK,nfree,rcK);
end

rankCap = 3*M.npatch*ng^2;
fprintf('Accepted ng            : %d after %d attempt(s)\n',ng,tryNo);
fprintf('Total domain GP        : %d\n',numel(gp.wA));
fprintf('Rank capacity / free   : %d / %d\n',rankCap,nfree);
fprintf('Accepted rank / rcond  : %d/%d / %.3e\n\n',rkK,nfree,rcK);

%% ========================================================================
%  4. NATURAL LOADS + FINAL SOLUTION
% ========================================================================
boundary_clock=tic;
[Fbd,appBd] = assembleBoundaryLoads(M,cfg,D,ng);
F = Fbody+Fbd;
boundary_time=toc(boundary_clock);
assembly_time = assembly_domain_time + boundary_time;

%U = U0;
%rhs = F(freeD)-K(freeD,fixD)*U(fixD);
%U(freeD) = Kff\rhs;

U = U0;
rhs = F(freeD)-K(freeD,fixD)*U(fixD);

solve_clock = tic;

U(freeD) = Kff\rhs;
solve_time = toc(solve_clock);
solution_time = assembly_time + solve_time;


reaction = K*U-F;
res = norm(reaction(freeD))/max(norm(rhs),1);

% Independent high-order physical-load resultant for verification.
appEx = exactAppliedResultant(M,cfg,D,40);
app = addResultants(appBody,appBd);

%% ========================================================================
%  5. DOMAIN ERROR NORMS AND ENERGY
% ========================================================================
num = evalGPField(M,U,cfg,D,gp);
ex  = exactField(num.xy,cfg,D);
wA  = gp.wA;

rel_L2_u = sqrt( ...
    sum(wA.*(num.u-ex.u).^2) / ...
    max(sum(wA.*ex.u.^2),eps) );

rel_L2_v = sqrt( ...
    sum(wA.*(num.v-ex.v).^2) / ...
    max(sum(wA.*ex.v.^2),eps) );


eU = sqrt(sum(wA.*((num.u-ex.u).^2+(num.v-ex.v).^2)) / ...
          max(sum(wA.*(ex.u.^2+ex.v.^2)),eps));

eS = sqrt(sum(wA.*sum((num.stress-ex.stress).^2,2)) / ...
          max(sum(wA.*sum(ex.stress.^2,2)),eps));

rel_L2_stress = eS;

enErr = 0; enRef = 0;
for k = 1:numel(wA)
    de = (num.strain(k,:)-ex.strain(k,:))';
    ee = ex.strain(k,:)';
    enErr = enErr+wA(k)*(de'*D*de);
    enRef = enRef+wA(k)*(ee'*D*ee);
end
eEn = sqrt(enErr/max(enRef,eps));

% Nodal displacement audit.
exN = exactField(M.node_xy,cfg,D);
u = U(M.idu); v = U(M.idv);

[~,id_A] = min((M.node_xy(:,1)-cfg.R).^2 + ...
                M.node_xy(:,2).^2);

[~,id_B] = min(M.node_xy(:,1).^2 + ...
               (M.node_xy(:,2)-cfg.R).^2);

u_A_num = u(id_A);
v_A_num = v(id_A);

u_B_num = u(id_B);
v_B_num = v(id_B);

exA = exactField([cfg.R,0],cfg,D);
exB = exactField([0,cfg.R],cfg,D);

u_A_exact = exA.u;
v_A_exact = exA.v;

u_B_exact = exB.u;
v_B_exact = exB.v;


max_abs_u = max(abs(u-exN.u));
max_abs_v = max(abs(v-exN.v));
duMax = max(hypot(u-exN.u,v-exN.v));



% Exact strain energy is integrated independently at higher quadrature.
SEex = exactStrainEnergy(M,cfg,D,max(20,ng+6));
SE   = 0.5*(U'*K*U);
eSE  = abs(SE-SEex)/max(abs(SEex),eps);

% Generalised Clapeyron work includes reaction work on nonzero prescribed DOFs.
Wext = F'*U + reaction(fixD)'*U(fixD);
clap = Wext/max(2*SE,eps);


rel_L2_strain = sqrt( ...
    sum(wA.*sum((num.strain-ex.strain).^2,2)) / ...
    max(sum(wA.*sum(ex.strain.^2,2)),eps) );



%% ========================================================================
%  6. GLOBAL EQUILIBRIUM / INTERFACE / CASE-SPECIFIC DIAGNOSTICS
% ========================================================================
Rx = sum(reaction(M.idu));
Ry = sum(reaction(M.idv));
Mr = sum(M.node_xy(:,1).*reaction(M.idv)-M.node_xy(:,2).*reaction(M.idu));
bal = [app.Fx+Rx, app.Fy+Ry, app.M+Mr];

intAudit = interfaceAudit(M,U,cfg,D);
probe = caseProbe(M,U,cfg,D);

%% ========================================================================
%  7. TEXT SUMMARY
% ========================================================================
fprintf('-------------------------- GEOMETRY / RPIM -----------------------------\n');
fprintf('Exact / numerical area               : %.12e / %.12e\n', ...
    exactArea(cfg),audit.area);
fprintf('Relative area error                  : %.3e\n', ...
    abs(audit.area-exactArea(cfg))/max(abs(exactArea(cfg)),eps));
fprintf('Curved-boundary radius error         : %.3e\n',geometryRadiusError(M,cfg));
fprintf('Partition-of-unity error             : %.3e\n',audit.errPU);
fprintf('Physical-coordinate reproduction err : %.3e\n',audit.errXY);
fprintf('Kronecker-delta error                : %.3e\n',kroneckerError(M,cfg));
fprintf('rcond(RPIM interpolation system)     : %.3e\n',audit.rcG);
fprintf('Minimum det(J)                       : %.3e\n',audit.Jmin);
fprintf('K symmetry error                     : %.3e\n\n', ...
    norm(K-K','fro')/max(norm(K,'fro'),eps));

fprintf('------------------------------- SOLVER ----------------------------------\n');
fprintf('Total / fixed / free DOFs            : %d / %d / %d\n', ...
    M.ndof,numel(fixD),nfree);
fprintf('Requested / active ng                : %d / %d\n',ng0,ng);
fprintf('rank(Kff)                            : %d / %d\n',rkK,nfree);
fprintf('rcond(Kff)                           : %.3e\n',rcK);
fprintf('Relative free-equation residual      : %.3e\n\n',res);

% fprintf('-------------------------- SOLUTION ACCURACY ----------------------------\n');
% fprintf('Max nodal displacement error         : %.6e m\n',duMax);
% fprintf('Relative L2 displacement error eU    : %.6e\n',eU);
% fprintf('Relative L2 stress error eS          : %.6e\n',eS);
% fprintf('Relative energy-norm error           : %.6e\n',eEn);
% fprintf('Exact / numerical strain energy      : %.12e / %.12e J\n',SEex,SE);
% fprintf('Relative scalar energy error         : %.6e\n',eSE);
% fprintf('Generalised Clapeyron ratio          : %.12f\n\n',clap);


fprintf('-------------------------- SOLUTION ACCURACY ----------------------------\n');

fprintf('Relative L2 error in u               : %.6e\n',rel_L2_u);
fprintf('Relative L2 error in v               : %.6e\n',rel_L2_v);

fprintf('Maximum |u-u_exact|                  : %.6e m\n',max_abs_u);
fprintf('Maximum |v-v_exact|                  : %.6e m\n',max_abs_v);

fprintf('Relative L2 strain error             : %.6e\n',rel_L2_strain);
fprintf('Relative L2 stress error             : %.6e\n',rel_L2_stress);

fprintf('Combined displacement error eU       : %.6e\n',eU);
fprintf('Relative energy-norm error           : %.6e\n\n',eEn);

fprintf('Representative displacement\n');

fprintf('  A=(R,0): u numerical/exact         : %.6e / %.6e m\n', u_A_num,u_A_exact);
fprintf('  A=(R,0): v numerical/exact         : %.6e / %.6e m\n', v_A_num,v_A_exact);
fprintf('  B=(0,R): u numerical/exact         : %.6e / %.6e m\n', u_B_num,u_B_exact);
fprintf('  B=(0,R): v numerical/exact         : %.6e / %.6e m\n\n', v_B_num,v_B_exact);


sig_exact = D*cfg.eps_const;

fprintf('Exact constant strain\n');
fprintf('  epsilon_xx                         : %.6e\n',cfg.eps_const(1));
fprintf('  epsilon_yy                         : %.6e\n',cfg.eps_const(2));
fprintf('  gamma_xy                           : %.6e\n',cfg.eps_const(3));

fprintf('Exact constant stress\n');
fprintf('  sigma_xx                           : %.6e Pa\n',sig_exact(1));
fprintf('  sigma_yy                           : %.6e Pa\n',sig_exact(2));
fprintf('  tau_xy                             : %.6e Pa\n\n',sig_exact(3));

fprintf('Timing\n');
fprintf('  Assembly time                      : %.6f s\n',assembly_time);
fprintf('  Solve time                         : %.6f s\n',solve_time);
fprintf('  Solution time                      : %.6f s\n\n',solution_time);

fprintf('------------------------- FORCE / MOMENT BALANCE ------------------------\n');
fprintf('Applied Fx numerical / reference     : %+.6e / %+.6e N\n',app.Fx,appEx.Fx);
fprintf('Applied Fy numerical / reference     : %+.6e / %+.6e N\n',app.Fy,appEx.Fy);
fprintf('Applied M  numerical / reference     : %+.6e / %+.6e N m\n',app.M,appEx.M);
fprintf('Reaction Rx / Ry / M                 : %+.6e / %+.6e / %+.6e\n',Rx,Ry,Mr);
fprintf('Balance Fx / Fy / M                  : %+.3e / %+.3e / %+.3e\n\n', ...
    bal(1),bal(2),bal(3));

if intAudit.nint > 0
    fprintf('--------------------------- PATCH INTERFACES ----------------------------\n');
    fprintf('Number of interfaces                 : %d\n',intAudit.nint);
    fprintf('Maximum geometry gap                 : %.3e m\n',intAudit.gap);
    fprintf('Maximum displacement jump            : %.3e m\n',intAudit.jumpU);
    fprintf('Normalized RMS stress jump           : %.3e\n\n',intAudit.jumpS);
end

printProbe(probe,cfg);

%% ========================================================================
%  8. PLOTS
% ========================================================================
plotFigure1_Discretisation(M,gp,cfg,D);
plotFigure2_DeformedComparison(M,U,cfg,D);
G = makeContourData(M,U,cfg,D,cfg.nplot);

%% Minimum and maximum contour values

fprintf('\n========================================\n');
fprintf('NUMERICAL CONTOUR RANGE\n');
fprintf('========================================\n');

field_names = {'u','v','sxx','syy','sxy'};

result_names = {'u [m]', ...
                'v [m]', ...
                'Sigma XX [Pa]', ...
                'Sigma YY [Pa]', ...
                'Tau XY [Pa]'};

for k = 1:numel(field_names)
    values = [];
    for ip = 1:numel(G)
        Z = G{ip};
        temp = Z.(field_names{k});
        values = [values;temp(:)];
    end
    fprintf('%-14s: Min = %.6e, Max = %.6e\n', ...
        result_names{k}, ...
        min(values,[],'omitnan'), ...
        max(values,[],'omitnan'));
end

plotFigure3_DisplacementContours(G,M,cfg);
plotFigure4_StressContours(G,M,cfg);
plotFigure5_ErrorContours(G,M,cfg);
plotFigure6_CaseProbe(M,U,cfg,D,probe);
plotFigure7_VerificationSummary(eU,eS,eEn,eSE,res,rcK,M,cfg,ng);

fprintf('%s completed\n',cfg.title);
fprintf('========================================================================\n\n');

%% ========================================================================
%  LOCAL FUNCTIONS
% ========================================================================

function M = buildModel(cfg)
switch cfg.family
    case 'rect'
        M = buildRectangle(cfg);
    case 'qann'
        M = buildQuarterAnnulus(cfg);
    case 'qdisc1'
        M = buildQuarterDisc1P(cfg);
    case 'qdisc3'
        M = buildQuarterDisc3P(cfg);
    case 'platehole'
        M = buildPlateHole(cfg);
    otherwise
        error('Unknown geometry family: %s',cfg.family);
end
M.seg = externalSegments(M,cfg);
M.intf = interfacePairs(M,cfg);
end

function M = buildRectangle(cfg)
M.kind='regular_single';
M.npatch=1;
P.cpw=[0 cfg.y0 1; cfg.L cfg.y0 1; 0 cfg.y0+cfg.H 1; cfg.L cfg.y0+cfg.H 1];
P.p=1; P.q=1; P.knotA=[0 0 1 1]; P.knotB=[0 0 1 1];
M.pat=P;
q=regularGrid(-1,1,-1,1,cfg.N,cfg.N);
M.rp_nodes=q;
ab=0.5*(q+1);
M.node_xy=geomXY(P,ab);
M.nn=size(q,1);
M.dc=estimateDC(M.rp_nodes);
end

function M = buildQuarterAnnulus(cfg)
M.kind='regular_single';
M.npatch=1;
w=1/sqrt(2);
P.cpw=[cfg.ri 0 1; cfg.ro 0 1; cfg.ri cfg.ri w; cfg.ro cfg.ro w; 0 cfg.ri 1; 0 cfg.ro 1];
P.p=1; P.q=2; P.knotA=[0 0 1 1]; P.knotB=[0 0 0 1 1 1];
M.pat=P;
q=regularGrid(-1,1,-1,1,cfg.N,cfg.N);
M.rp_nodes=q;
ab=0.5*(q+1);
M.node_xy=geomXY(P,ab);
M.nn=size(q,1);
M.dc=estimateDC(M.rp_nodes);
end

function M = buildQuarterDisc1P(cfg)
M.kind='collapsed';
M.npatch=1;
w=1/sqrt(2);
P.cpw=[0 0 1; cfg.R 0 1; 0 0 w; cfg.R cfg.R w; 0 0 1; 0 cfg.R 1];
P.p=1; P.q=2; P.knotA=[0 0 1 1]; P.knotB=[0 0 0 1 1 1];
M.pat=P;
% Raw N x N chart, but every a=0 representative is ONE physical centre DOF.
ab=regularGrid(0,1,0,1,cfg.N,cfg.N);
keep=ab(:,1)>1e-14;
M.rp_nc=ab(keep,:);
M.a_nc=M.rp_nc(:,1);
xy_nc=geomXY(P,M.rp_nc);
M.node_xy=[[0 0];xy_nc];
M.node_rep=[[0 0];M.rp_nc];
M.nn=size(M.node_xy,1);
M.dc=estimateDC(M.rp_nc);
end

function M = buildQuarterDisc3P(cfg)
M.kind='multipatch3';
M.npatch=3;
M.cbar=cfg.c/cfg.R;
M.pat=makeDisc3Patches(cfg.R,cfg.c);
allxy=[]; allq=[]; allip=[]; allab=[];
for ip=1:3
    ab=regularGrid(0,1,0,1,cfg.N,cfg.N);
    xy=geomXY(M.pat(ip),ab);
    q=chart3(ip,ab,M.cbar);
    allxy=[allxy;xy]; %#ok<AGROW>
    allq=[allq;q]; %#ok<AGROW>
    allip=[allip;ip*ones(size(ab,1),1)]; %#ok<AGROW>
    allab=[allab;ab]; %#ok<AGROW>
end
[node_xy,map]=mergeNodes(allxy,1e-10*cfg.R);
node_q=zeros(size(node_xy)); count=zeros(size(node_xy,1),1);
for i=1:numel(map)
    id=map(i);
    node_q(id,:)=node_q(id,:)+allq(i,:);
    count(id)=count(id)+1;
end
node_q=node_q./count;
% Hard topology audit: every duplicate must have the same global chart point.
for i=1:numel(map)
    if norm(allq(i,:)-node_q(map(i),:),inf)>5e-10
        error('Three-patch global chart mismatch at a merged physical node.');
    end
end
M.node_xy=node_xy;
M.rp_nodes=node_q;
M.nn=size(node_xy,1);
M.dc=estimateDC(M.rp_nodes);
M.raw_map=map; M.raw_ip=allip; M.raw_ab=allab;
end

function M = buildPlateHole(cfg)
M.kind='platehole';
M.npatch=2;
M.pat=makeHolePatches(cfg.a0,cfg.L,cfg.L,pi/4);
q=regularGrid(-1,1,-1,1,cfg.N,cfg.N);
M.rp_nodes=q;
M.node_xy=plateHoleMapQ(q,M.pat);
M.nn=size(q,1);
M.dc=estimateDC(M.rp_nodes);
end

function q = regularGrid(x1,x2,y1,y2,nx,ny)
x=linspace(x1,x2,nx); y=linspace(y1,y2,ny);
[X,Y]=meshgrid(x,y);
q=sortrows([X(:),Y(:)],[2 1]);
end

function dc = estimateDC(x)
n=size(x,1);
if n<2, dc=1; return; end
dmin=inf(n,1);
for i=1:n
    d=hypot(x(:,1)-x(i,1),x(:,2)-x(i,2));
    d(i)=inf;
    dmin(i)=min(d);
end
dc=median(dmin(isfinite(dmin) & dmin>0));
if isempty(dc) || ~isfinite(dc) || dc<=0, dc=1; end
end



function [U0,fixD] = essentialBC(M,cfg,D)

U0 = zeros(2*M.nn,1);
isFix = false(2*M.nn,1);

x = M.node_xy(:,1);
y = M.node_xy(:,2);
r = hypot(x,y);

scale = max(max(abs(M.node_xy(:))),1);
tol = 1e-9*scale;

switch cfg.case_kind

    case {'constant','shear'}

        if strcmp(cfg.family,'qdisc1') && ...
                strcmp(cfg.case_kind,'constant')

            % TYPE C CONSTANT STRAIN PATCH TEST
            % (0,0): u = 0, v = 0
            % (0,R): u = 0

            [~,id_O] = min(x.^2 + y.^2);
            [~,id_B] = min(x.^2 + (y-cfg.R).^2);

            assert(hypot(x(id_O),y(id_O)) < tol, ...
                'Origin node not found.');

            assert(hypot(x(id_B),y(id_B)-cfg.R) < tol, ...
                'Upper-left node not found.');

            isFix(M.idu(id_O)) = true;
            isFix(M.idv(id_O)) = true;
            isFix(M.idu(id_B)) = true;

            fprintf('\nTYPE C POINT CONSTRAINTS\n');
            fprintf('Origin node: %d\n',id_O);
            fprintf('Upper-left node: %d\n',id_B);

        else
            % Original BC for other benchmark cases
            switch cfg.family
                case 'rect'
                    ids = find(abs(x)<tol);
                case 'qann'
                    ids = find(abs(r-cfg.ri)<tol);
                case {'qdisc1','qdisc3'}
                    ids = find(abs(y)<tol);
                case 'platehole'
                    ids = find(abs(y)<tol);
                otherwise
                    error('Unsupported patch-test family.');
            end

            ex = exactField(M.node_xy(ids,:),cfg,D);

            U0(M.idu(ids)) = ex.u;
            U0(M.idv(ids)) = ex.v;

            isFix(M.idu(ids)) = true;
            isFix(M.idv(ids)) = true;
        end

    case 'timoshenko'

        ids = find(abs(x)<tol);
        ex = exactField(M.node_xy(ids,:),cfg,D);

        U0(M.idu(ids)) = ex.u;
        U0(M.idv(ids)) = ex.v;

        isFix(M.idu(ids)) = true;
        isFix(M.idv(ids)) = true;

    case 'lame'

        ix = find(abs(y)<tol);
        iy = find(abs(x)<tol);

        isFix(M.idv(ix)) = true;
        isFix(M.idu(iy)) = true;

    case {'rotating','kirsch'}

        ix = find(abs(y)<tol);
        iy = find(abs(x)<tol);

        isFix(M.idv(ix)) = true;
        isFix(M.idu(iy)) = true;

    otherwise
        error('Unknown case_kind: %s',cfg.case_kind);
end

fixD = find(isFix);

end




% function [U0,fixD] = essentialBC(M,cfg,D)
% U0=zeros(2*M.nn,1);
% isFix=false(2*M.nn,1);
% x=M.node_xy(:,1); y=M.node_xy(:,2); r=hypot(x,y);
% scale=max(max(abs(M.node_xy(:))),1);
% tol=1e-9*scale;
% 
% switch cfg.case_kind
%     case {'constant','shear'}
%         switch cfg.family
%             case 'rect'
%                 ids=find(abs(x)<tol);
%             case 'qann'
%                 ids=find(abs(r-cfg.ri)<tol);
%             case {'qdisc1','qdisc3'}
%                 ids=find(abs(y)<tol);
%             case 'platehole'
%                 ids=find(abs(y)<tol);
%             otherwise
%                 error('Unsupported patch-test family.');
%         end
%         ex=exactField(M.node_xy(ids,:),cfg,D);
%         U0(M.idu(ids))=ex.u; U0(M.idv(ids))=ex.v;
%         isFix(M.idu(ids))=true; isFix(M.idv(ids))=true;
% 
%     case 'timoshenko'
%         ids=find(abs(x)<tol);
%         ex=exactField(M.node_xy(ids,:),cfg,D);
%         U0(M.idu(ids))=ex.u; U0(M.idv(ids))=ex.v;
%         isFix(M.idu(ids))=true; isFix(M.idv(ids))=true;
% 
%     case 'lame'
%         ix=find(abs(y)<tol);     % theta=0 -> v=0
%         iy=find(abs(x)<tol);     % theta=pi/2 -> u=0
%         isFix(M.idv(ix))=true;
%         isFix(M.idu(iy))=true;
% 
%     case {'rotating','kirsch'}
%         ix=find(abs(y)<tol);     % x-axis -> v=0
%         iy=find(abs(x)<tol);     % y-axis -> u=0
%         isFix(M.idv(ix))=true;
%         isFix(M.idu(iy))=true;
% 
%     otherwise
%         error('Unknown case_kind: %s',cfg.case_kind);
% end
% fixD=find(isFix);
% end

function [K,Fbody,gp,audit,app] = assembleDomain(M,cfg,D,ng)
ndof=2*M.nn;
K=zeros(ndof); Fbody=zeros(ndof,1);
[xg,wg]=Gauss2D([0 1],[0 1],ng);
ngp=M.npatch*size(xg,1);
gp.ip=zeros(ngp,1); gp.ab=zeros(ngp,2); gp.xy=zeros(ngp,2); gp.wA=zeros(ngp,1);
audit.area=0; audit.Jmin=inf; audit.errPU=0; audit.errXY=0; audit.rcG=inf;
app=zeroResultant();
kall=0;
for ip=1:M.npatch
    [N,Na,Nb,rcG]=shapeBatch(M,ip,xg,cfg);
    audit.rcG=min(audit.rcG,rcG);
    [xy,dRda,dRdb]=geomEval(M.pat(ip),xg);
    for g=1:size(xg,1)
        J=[dRda(g,:);dRdb(g,:)]*M.pat(ip).cpw(:,1:2);
        detJ=det(J);
        if detJ<=0
            error('Non-positive NURBS Jacobian: patch=%d gp=%d detJ=%.3e.',ip,g,detJ);
        end
        dNxy=J\[Na(g,:);Nb(g,:)];
        B=zeros(3,ndof);
        B(1,M.idu)=dNxy(1,:);
        B(2,M.idv)=dNxy(2,:);
        B(3,M.idu)=dNxy(2,:);
        B(3,M.idv)=dNxy(1,:);
        wA=wg(g)*detJ;
        K=K+cfg.thick*wA*(B'*D*B);
        audit.area=audit.area+wA;
        audit.Jmin=min(audit.Jmin,detJ);
        audit.errPU=max(audit.errPU,abs(sum(N(g,:))-1));
        audit.errXY=max(audit.errXY,max(abs(N(g,:)*M.node_xy-xy(g,:))));
        kall=kall+1;
        gp.ip(kall)=ip; gp.ab(kall,:)=xg(g,:); gp.xy(kall,:)=xy(g,:); gp.wA(kall)=wA;

        if strcmp(cfg.case_kind,'rotating')
            b=cfg.rho*cfg.omega^2*xy(g,:);
            Fbody(M.idu)=Fbody(M.idu)+cfg.thick*wA*N(g,:)'*b(1);
            Fbody(M.idv)=Fbody(M.idv)+cfg.thick*wA*N(g,:)'*b(2);
            app.Fx=app.Fx+cfg.thick*wA*b(1);
            app.Fy=app.Fy+cfg.thick*wA*b(2);
            app.M=app.M+cfg.thick*wA*(xy(g,1)*b(2)-xy(g,2)*b(1));
        end
    end
end
end

function [F,app] = assembleBoundaryLoads(M,cfg,D,ng)
F=zeros(2*M.nn,1); app=zeroResultant();
[s,w]=Gauss1D(0,1,ng);
for is=1:numel(M.seg)
    seg=M.seg(is);
    mode=loadMode(seg.role,cfg);
    if strcmp(mode,'none'), continue; end
    ab=sidePoints(seg.side,s);
    [N,~,~,~]=shapeBatch(M,seg.ip,ab,cfg);
    [xy,dRda,dRdb]=geomEval(M.pat(seg.ip),ab);
    for g=1:ng
        [tg,n]=sideTangentNormal(seg.side,dRda(g,:),dRdb(g,:),M.pat(seg.ip));
        ds=w(g)*norm(tg);
        if strcmp(mode,'exact')
            ex=exactField(xy(g,:),cfg,D);
            sx=ex.stress(1); sy=ex.stress(2); txy=ex.stress(3);
            tr=[sx*n(1)+txy*n(2), txy*n(1)+sy*n(2)];
        elseif strcmp(mode,'pressure_inner')
            tr=-cfg.pi*n;
        elseif strcmp(mode,'pressure_outer')
            tr=-cfg.po*n;
        else
            error('Unknown boundary load mode.');
        end
        sc=cfg.thick*ds;
        F(M.idu)=F(M.idu)+sc*N(g,:)'*tr(1);
        F(M.idv)=F(M.idv)+sc*N(g,:)'*tr(2);
        app.Fx=app.Fx+sc*tr(1);
        app.Fy=app.Fy+sc*tr(2);
        app.M=app.M+sc*(xy(g,1)*tr(2)-xy(g,2)*tr(1));
    end
end
end


function mode = loadMode(role,cfg)

mode = 'none';

% Type C constant strain quarter-disc benchmark:
% Exact traction on all external boundaries.
if strcmp(cfg.case_kind,'constant') && ...
        strcmp(cfg.family,'qdisc1')

    mode = 'exact';
    return;
end

switch cfg.case_kind

    case {'constant','shear'}

        switch cfg.family
            case 'rect'
                ebc = 'left';
            case 'qann'
                ebc = 'inner';
            case {'qdisc1','qdisc3'}
                ebc = 'xaxis';
            case 'platehole'
                ebc = 'bottom';
            otherwise
                ebc = '';
        end

        if ~strcmp(role,ebc)
            mode = 'exact';
        end

    case 'timoshenko'
        if strcmp(role,'right')
            mode = 'exact';
        end

    case 'lame'
        if strcmp(role,'inner')
            mode = 'pressure_inner';
        elseif strcmp(role,'outer')
            mode = 'pressure_outer';
        end

    case 'kirsch'
        if strcmp(role,'right') || strcmp(role,'top')
            mode = 'exact';
        end

    case 'rotating'
        mode = 'none';
end

end



% function mode = loadMode(role,cfg)
% mode='none';
% switch cfg.case_kind
%     case {'constant','shear'}
%         switch cfg.family
%             case 'rect',      ebc='left';
%             case 'qann',      ebc='inner';
%             case {'qdisc1','qdisc3'}, ebc='xaxis';
%             case 'platehole', ebc='bottom';
%             otherwise, ebc='';
%         end
%         if ~strcmp(role,ebc), mode='exact'; end
%     case 'timoshenko'
%         if strcmp(role,'right'), mode='exact'; end
%     case 'lame'
%         if strcmp(role,'inner'), mode='pressure_inner'; end
%         if strcmp(role,'outer'), mode='pressure_outer'; end
%     case 'kirsch'
%         if strcmp(role,'right') || strcmp(role,'top'), mode='exact'; end
%     case 'rotating'
%         mode='none';
% end
% end

function app = exactAppliedResultant(M,cfg,D,ng)
% High-order physical integration, independent of RPIM interpolation weights.
app=zeroResultant();
[s,w]=Gauss1D(0,1,ng);
for is=1:numel(M.seg)
    seg=M.seg(is); mode=loadMode(seg.role,cfg);
    if strcmp(mode,'none'), continue; end
    ab=sidePoints(seg.side,s);
    [xy,dRda,dRdb]=geomEval(M.pat(seg.ip),ab);
    for g=1:ng
        [tg,n]=sideTangentNormal(seg.side,dRda(g,:),dRdb(g,:),M.pat(seg.ip));
        ds=w(g)*norm(tg);
        if strcmp(mode,'exact')
            ex=exactField(xy(g,:),cfg,D);
            sx=ex.stress(1); sy=ex.stress(2); txy=ex.stress(3);
            tr=[sx*n(1)+txy*n(2), txy*n(1)+sy*n(2)];
        elseif strcmp(mode,'pressure_inner')
            tr=-cfg.pi*n;
        else
            tr=-cfg.po*n;
        end
        sc=cfg.thick*ds;
        app.Fx=app.Fx+sc*tr(1); app.Fy=app.Fy+sc*tr(2);
        app.M=app.M+sc*(xy(g,1)*tr(2)-xy(g,2)*tr(1));
    end
end
if strcmp(cfg.case_kind,'rotating')
    [xg,wg]=Gauss2D([0 1],[0 1],ng);
    for ip=1:M.npatch
        [xy,dRda,dRdb]=geomEval(M.pat(ip),xg);
        for g=1:size(xg,1)
            J=[dRda(g,:);dRdb(g,:)]*M.pat(ip).cpw(:,1:2);
            wA=wg(g)*det(J);
            b=cfg.rho*cfg.omega^2*xy(g,:);
            sc=cfg.thick*wA;
            app.Fx=app.Fx+sc*b(1); app.Fy=app.Fy+sc*b(2);
            app.M=app.M+sc*(xy(g,1)*b(2)-xy(g,2)*b(1));
        end
    end
end
end

function out = zeroResultant()
out=struct('Fx',0,'Fy',0,'M',0);
end

function c = addResultants(a,b)
c=struct('Fx',a.Fx+b.Fx,'Fy',a.Fy+b.Fy,'M',a.M+b.M);
end

function num = evalGPField(M,U,cfg,D,gp)
num=emptyField(numel(gp.wA));
for ip=1:M.npatch
    ids=find(gp.ip==ip);
    if isempty(ids), continue; end
    f=evalAtPatch(M,ip,gp.ab(ids,:),U,cfg,D);
    num=insertField(num,f,ids);
end
end

function f = evalAtPatch(M,ip,ab,U,cfg,D)
[N,Na,Nb,~]=shapeBatch(M,ip,ab,cfg);
[xy,dRda,dRdb]=geomEval(M.pat(ip),ab);
np=size(ab,1); strain=zeros(np,3); stress=zeros(np,3);
u=N*U(M.idu); v=N*U(M.idv);
for g=1:np
    J=[dRda(g,:);dRdb(g,:)]*M.pat(ip).cpw(:,1:2);
    if abs(det(J))<1e-14
        strain(g,:)=nan; stress(g,:)=nan; continue;
    end
    dNxy=J\[Na(g,:);Nb(g,:)];
    B=zeros(3,2*M.nn);
    B(1,M.idu)=dNxy(1,:); B(2,M.idv)=dNxy(2,:);
    B(3,M.idu)=dNxy(2,:); B(3,M.idv)=dNxy(1,:);
    strain(g,:)=(B*U)'; stress(g,:)=(D*(B*U))';
end
f=fieldStruct(xy,u,v,strain,stress);
end

function [N,Na,Nb,rcG] = shapeBatch(M,ip,ab,cfg)
switch M.kind
    case 'regular_single'
        q=2*ab-1;
        [N,N1,N2,rcG]=RPIM_SF(q,M.rp_nodes,cfg.qMQ,cfg.alpha_c,M.dc,cfg.pd);
        Na=2*N1; Nb=2*N2;
    case 'platehole'
        q=holeAB2Q(ab,ip);
        [N,N1,N2,rcG]=RPIM_SF(q,M.rp_nodes,cfg.qMQ,cfg.alpha_c,M.dc,cfg.pd);
        Na=2*N1; Nb=N2;
    case 'multipatch3'
        [q,H]=chart3(ip,ab,M.cbar);
        [N,N1,N2,rcG]=RPIM_SF(q,M.rp_nodes,cfg.qMQ,cfg.alpha_c,M.dc,cfg.pd);
        Na=zeros(size(N)); Nb=zeros(size(N));
        for k=1:size(ab,1)
            Na(k,:)=H(k,1,1)*N1(k,:)+H(k,1,2)*N2(k,:);
            Nb(k,:)=H(k,2,1)*N1(k,:)+H(k,2,2)*N2(k,:);
        end
    case 'collapsed'
        [N,Na,Nb,rcG]=collapsedSF(ab,M,cfg);
    otherwise
        error('Unknown field mapping kind.');
end
end

function [N,Na,Nb,rcG] = collapsedSF(ab,M,cfg)
% Single-valued collapsed-centre interpolation:
%   u(a,b)=u_c + a*sum_i Nbar_i(a,b)*(u_i-u_c)/a_i
% and the same for v.  This makes the complete a=0 edge exactly one centre
% unknown while retaining interpolatory values at all non-centre nodes.
[Nb0,Na0,Nbb0,rcG]=RPIM_SF(ab,M.rp_nc,cfg.qMQ,cfg.alpha_c,M.dc,cfg.pd);
a=ab(:,1); inva=(1./M.a_nc)';
S=bsxfun(@times,a,inva);
N=zeros(size(ab,1),M.nn); Na=N; Nb=N;
N(:,2:end)=Nb0.*S;
Na(:,2:end)=bsxfun(@times,Nb0,inva)+Na0.*S;
Nb(:,2:end)=Nbb0.*S;
N(:,1)=1-sum(N(:,2:end),2);
Na(:,1)=-sum(Na(:,2:end),2);
Nb(:,1)=-sum(Nb(:,2:end),2);
end

function e = kroneckerError(M,cfg)
if strcmp(M.kind,'collapsed')
    [N,~,~,~]=collapsedSF(M.node_rep,M,cfg);
else
    [N,~,~,~]=RPIM_SF(M.rp_nodes,M.rp_nodes,cfg.qMQ,cfg.alpha_c,M.dc,cfg.pd);
end
e=max(abs(N(:)-reshape(eye(M.nn),[],1)));
end

function ex = exactField(xy,cfg,D)
if isvector(xy) && numel(xy)==2, xy=reshape(xy,1,2); end
x=xy(:,1); y=xy(:,2); np=size(xy,1);
switch cfg.case_kind
    case {'constant','shear'}
        if strcmp(cfg.case_kind,'constant'), eps0=cfg.eps_const; else, eps0=cfg.eps_shear; end
        u=eps0(1)*x+0.5*eps0(3)*y;
        v=eps0(2)*y+0.5*eps0(3)*x;
        strain=repmat(eps0',np,1);
        sig=(D*eps0)'; stress=repmat(sig,np,1);

    case 'timoshenko'
        L=cfg.L; H=cfg.H; E=cfg.E; nu=cfg.nu; P=cfg.P;
        I=cfg.thick*H^3/12;
        u=P*y/(6*E*I).*((6*L-3*x).*x+(2+nu)*(y.^2-H^2/4));
        v=-P/(6*E*I).*(3*nu*y.^2.*(L-x)+(4+5*nu)*H^2*x/4+(3*L-x).*x.^2);
        sx=P*(L-x).*y/I;
        sy=zeros(np,1);
        txy=-P/(2*I)*(H^2/4-y.^2);
        stress=[sx sy txy];
        strain=(D\stress')';

    case 'lame'
        r=hypot(x,y); th=atan2(y,x); c=cos(th); s=sin(th);
        A=(cfg.pi*cfg.ri^2-cfg.po*cfg.ro^2)/(cfg.ro^2-cfg.ri^2);
        B=cfg.ri^2*cfg.ro^2*(cfg.pi-cfg.po)/(cfg.ro^2-cfg.ri^2);
        sr=A-B./r.^2; st=A+B./r.^2;
        ur=((1-cfg.nu)*A.*r+(1+cfg.nu)*B./r)/cfg.E;
        u=ur.*c; v=ur.*s;
        sx=sr.*c.^2+st.*s.^2;
        sy=sr.*s.^2+st.*c.^2;
        txy=(sr-st).*s.*c;
        stress=[sx sy txy]; strain=(D\stress')';

    case 'rotating'
        r=hypot(x,y); th=atan2(y,x); c=cos(th); s=sin(th);
        q=cfg.rho*cfg.omega^2;
        sr=q*(3+cfg.nu)/8*(cfg.R^2-r.^2);
        st=q/8*((3+cfg.nu)*cfg.R^2-(1+3*cfg.nu)*r.^2);
        ur=q*r/(8*cfg.E).*((3+cfg.nu)*(1-cfg.nu)*cfg.R^2-(1-cfg.nu^2)*r.^2);
        u=ur.*c; v=ur.*s;
        sx=sr.*c.^2+st.*s.^2;
        sy=sr.*s.^2+st.*c.^2;
        txy=(sr-st).*s.*c;
        stress=[sx sy txy]; strain=(D\stress')';

    case 'kirsch'
        a=cfg.a0; Tx=cfg.Tx; E=cfg.E; nu=cfg.nu;
        r=hypot(x,y); th=atan2(y,x); c=cos(th); s=sin(th);
        c2=cos(2*th); s2=sin(2*th);
        al=(a./r).^2; be=(a./r).^4;
        sr=0.5*Tx*((1-al)+(1-4*al+3*be).*c2);
        st=0.5*Tx*((1+al)-(1+3*be).*c2);
        tr=-0.5*Tx*(1+2*al-3*be).*s2;
        ur=Tx/(2*E)*((1-nu).*r+(1+nu)*a^2./r+ ...
            ((1+nu).*r+4*a^2./r-(1+nu)*a^4./r.^3).*c2);
        ut=-Tx/(2*E)*((1+nu).*r+2*(1-nu)*a^2./r+(1+nu)*a^4./r.^3).*s2;
        u=ur.*c-ut.*s; v=ur.*s+ut.*c;
        sx=sr.*c.^2+st.*s.^2-2*tr.*s.*c;
        sy=sr.*s.^2+st.*c.^2+2*tr.*s.*c;
        txy=(sr-st).*s.*c+tr.*(c.^2-s.^2);
        stress=[sx sy txy]; strain=(D\stress')';
    otherwise
        error('Unknown exact field case.');
end
ex=fieldStruct(xy,u,v,strain,stress);
end

function f = fieldStruct(xy,u,v,strain,stress)
r=hypot(xy(:,1),xy(:,2)); th=atan2(xy(:,2),xy(:,1)); c=cos(th); s=sin(th);
sx=stress(:,1); sy=stress(:,2); txy=stress(:,3);
sr=sx.*c.^2+sy.*s.^2+2*txy.*s.*c;
st=sx.*s.^2+sy.*c.^2-2*txy.*s.*c;
tr=(sy-sx).*s.*c+txy.*(c.^2-s.^2);
vm=sqrt(sx.^2-sx.*sy+sy.^2+3*txy.^2);
f=struct('xy',xy,'u',u,'v',v,'strain',strain,'stress',stress, ...
    'r',r,'theta',th,'sigR',sr,'sigT',st,'tauRT',tr,'vonMises',vm);
end

function f = emptyField(n)
f=fieldStruct(zeros(n,2),zeros(n,1),zeros(n,1),zeros(n,3),zeros(n,3));
end

function a = insertField(a,b,ids)
fn=fieldnames(a);
for k=1:numel(fn)
    nm=fn{k};
    if size(a.(nm),2)==1, a.(nm)(ids,1)=b.(nm); else, a.(nm)(ids,:)=b.(nm); end
end
end

function SE = exactStrainEnergy(M,cfg,D,ng)
[xg,wg]=Gauss2D([0 1],[0 1],ng); SE=0;
for ip=1:M.npatch
    [xy,dRda,dRdb]=geomEval(M.pat(ip),xg);
    ex=exactField(xy,cfg,D);
    for g=1:size(xg,1)
        J=[dRda(g,:);dRdb(g,:)]*M.pat(ip).cpw(:,1:2);
        wA=wg(g)*det(J);
        SE=SE+0.5*cfg.thick*wA*(ex.strain(g,:)*ex.stress(g,:)');
    end
end
end

function A = exactArea(cfg)
switch cfg.family
    case 'rect', A=cfg.L*cfg.H;
    case 'qann', A=pi*(cfg.ro^2-cfg.ri^2)/4;
    case {'qdisc1','qdisc3'}, A=pi*cfg.R^2/4;
    case 'platehole', A=cfg.L^2-pi*cfg.a0^2/4;
end
end

function e = geometryRadiusError(M,cfg)
e=0; s=linspace(0,1,201)';
for k=1:numel(M.seg)
    role=M.seg(k).role;
    target=[];
    if strcmp(cfg.family,'qann') && strcmp(role,'inner'), target=cfg.ri; end
    if strcmp(cfg.family,'qann') && strcmp(role,'outer'), target=cfg.ro; end
    if (strcmp(cfg.family,'qdisc1')||strcmp(cfg.family,'qdisc3')) && strcmp(role,'rim'), target=cfg.R; end
    if strcmp(cfg.family,'platehole') && strcmp(role,'hole'), target=cfg.a0; end
    if isempty(target), continue; end
    ab=sidePoints(M.seg(k).side,s); xy=geomXY(M.pat(M.seg(k).ip),ab);
    e=max(e,max(abs(hypot(xy(:,1),xy(:,2))-target)));
end
end

function A = interfaceAudit(M,U,cfg,D)
A=struct('nint',numel(M.intf),'gap',0,'jumpU',0,'jumpS',0);
if isempty(M.intf), return; end
s=linspace(0,1,101)'; sscale=stressScale(cfg);
ss=[];
for k=1:numel(M.intf)
    I=M.intf(k);
    ab1=sidePoints(I.side1,s);
    if I.reverse, s2=flipud(s); else, s2=s; end
    ab2=sidePoints(I.side2,s2);
    f1=evalAtPatch(M,I.ip1,ab1,U,cfg,D);
    f2=evalAtPatch(M,I.ip2,ab2,U,cfg,D);
    A.gap=max(A.gap,max(hypot(f1.xy(:,1)-f2.xy(:,1),f1.xy(:,2)-f2.xy(:,2))));
    A.jumpU=max(A.jumpU,max(hypot(f1.u-f2.u,f1.v-f2.v)));
    ds=sum((f1.stress-f2.stress).^2,2);
    ss=[ss;ds]; %#ok<AGROW>
end
A.jumpS=sqrt(mean(ss))/max(sscale,eps);
end

function s = stressScale(cfg)
switch cfg.case_kind
    case {'constant','shear'}
        if strcmp(cfg.case_kind,'constant'), e=cfg.eps_const; else, e=cfg.eps_shear; end
        D=cfg.E/(1-cfg.nu^2)*[1 cfg.nu 0;cfg.nu 1 0;0 0 (1-cfg.nu)/2];
        s=norm(D*e);
    case 'timoshenko', s=abs(cfg.P)/(cfg.thick*cfg.H);
    case 'lame', s=max(abs([cfg.pi cfg.po]));
    case 'rotating', s=cfg.rho*cfg.omega^2*cfg.R^2;
    case 'kirsch', s=abs(cfg.Tx);
end
end

function P = caseProbe(M,U,cfg,D)
P=struct('kind',cfg.case_kind);
switch cfg.case_kind
    case 'timoshenko'
        ab=[1 0.5]; f=evalAtPatch(M,1,ab,U,cfg,D); ex=exactField(f.xy,cfg,D);
        P.tip_num=f.v; P.tip_exact=ex.v; P.tip_err=abs(f.v-ex.v)/max(abs(ex.v),eps);
    case 'lame'
        b=0.5*ones(121,1); a=linspace(0,1,121)';
        f=evalAtPatch(M,1,[a b],U,cfg,D); ex=exactField(f.xy,cfg,D);
        P.r=f.r; P.sr=f.sigR; P.st=f.sigT; P.srEx=ex.sigR; P.stEx=ex.sigT;
        P.eSr=relL2(f.sigR,ex.sigR); P.eSt=relL2(f.sigT,ex.sigT);
    case 'rotating'
        [f,ex]=rotatingRadialProfile(M,U,cfg,D);
        P.r=f.r; P.ur=f.u.*cos(f.theta)+f.v.*sin(f.theta);
        P.urEx=ex.u.*cos(ex.theta)+ex.v.*sin(ex.theta);
        P.sr=f.sigR; P.st=f.sigT; P.srEx=ex.sigR; P.stEx=ex.sigT;
    case 'kirsch'
        [f,ex]=holeProfile(M,U,cfg,D);
        [P.Kt,ii]=max(f.sigT/cfg.Tx); P.KtExact=3; P.theta=f.theta*180/pi;
        P.st=f.sigT/cfg.Tx; P.stEx=ex.sigT/cfg.Tx; P.thetaKt=P.theta(ii);
        P.eKt=abs(P.Kt-3)/3;
    otherwise
        P.maxStressErr=nan;
end
end

function [f,ex] = rotatingRadialProfile(M,U,cfg,D)
if strcmp(cfg.family,'qdisc1')
    a=linspace(1e-6,1,161)'; ab=[a,0.5*ones(size(a))];
    f=evalAtPatch(M,1,ab,U,cfg,D);
elseif strcmp(cfg.family,'qdisc3')
    % 45-degree ray: central-patch diagonal followed by the P2/P3 interface.
    s1=linspace(1e-6,1,90)'; ab1=[s1 s1]; f1=evalAtPatch(M,1,ab1,U,cfg,D);
    s2=linspace(0,1,90)'; ab2=[s2 ones(size(s2))]; f2=evalAtPatch(M,2,ab2,U,cfg,D);
    f=concatFields(f1,f2,2);
else
    error('Rotating radial profile only applies to quarter discs.');
end
[~,ix]=sort(f.r); f=reorderField(f,ix); ex=exactField(f.xy,cfg,D);
end

function [f,ex] = holeProfile(M,U,cfg,D)
s=linspace(0,1,121)';
f1=evalAtPatch(M,1,[zeros(size(s)) s],U,cfg,D);
f2=evalAtPatch(M,2,[zeros(size(s)) s],U,cfg,D);
f=concatFields(f1,f2,1);
[~,ix]=sort(f.theta); f=reorderField(f,ix); ex=exactField(f.xy,cfg,D);
end

function f = concatFields(a,b,skipFirst)
if skipFirst, ids=2:size(b.xy,1); else, ids=1:size(b.xy,1); end
f=a; fn=fieldnames(f);
for k=1:numel(fn), f.(fn{k})=[a.(fn{k});b.(fn{k})(ids,:)]; end
end

function f = reorderField(f,ix)
fn=fieldnames(f); for k=1:numel(fn), f.(fn{k})=f.(fn{k})(ix,:); end
end

function printProbe(P,cfg)
fprintf('--------------------------- CASE-SPECIFIC PROBE -------------------------\n');
switch cfg.case_kind
    case 'timoshenko'
        fprintf('Tip v numerical / exact              : %+.12e / %+.12e m\n',P.tip_num,P.tip_exact);
        fprintf('Tip displacement relative error      : %.6e\n\n',P.tip_err);
    case 'lame'
        fprintf('Radial-path L2 sigma_r / sigma_theta : %.6e / %.6e\n\n',P.eSr,P.eSt);
    case 'rotating'
        fprintf('Rotating-disk radial profile          : evaluated at theta=45 deg\n\n');
    case 'kirsch'
        fprintf('Kt numerical / exact                 : %.8f / 3.00000000\n',P.Kt);
        fprintf('Kt relative error                    : %.6e\n',P.eKt);
        fprintf('Numerical Kt location                : %.4f deg\n\n',P.thetaKt);
    otherwise
        fprintf('Patch-test primary probes            : eU, eS and energy error above\n\n');
end
end

function e = relL2(a,b)
e=norm(a-b)/max(norm(b),eps);
end

function plotFigure1_Discretisation(M,gp,cfg,D)
figure(1); clf; set(gcf,'Color','w','Name',[cfg.case_id ' Fig1 Discretisation']); hold on;
plotKnotSpans(M,0.65*[1 1 1],0.8,'DisplayName','Knot span lines');
plotPhysicalBoundary(M,cfg,[0 0 0],1.8);
plotInterfaces(M,cfg,[0.85 0.65 0.00],2.2);
scatter(M.node_xy(:,1),M.node_xy(:,2),26,'k','filled','DisplayName','Field nodes');
scatter(gp.xy(:,1),gp.xy(:,2),10,[0.20 0.60 0.20],'filled', ...
    'MarkerFaceAlpha',0.30,'DisplayName','Gauss points');
for ip = 1:M.npatch
    cp = M.pat(ip).cpw(:,1:2);
    scatter(cp(:,1),cp(:,2),52,'s','MarkerEdgeColor',[0 0.2 0.8], ...
        'MarkerFaceColor',[0.60 0.82 1.00], ...
        'DisplayName',sprintf('Patch %d control points',ip));
end
annotateBoundaryConditions(M,cfg,D);


if strcmp(cfg.family,'qdisc1') && ...
        strcmp(cfg.case_kind,'constant')

    plot(0,0,'ks','MarkerSize',9, ...
        'MarkerFaceColor','k', ...
        'DisplayName','Origin: u=v=0');

    plot(0,cfg.R,'md','MarkerSize',9, ...
        'MarkerFaceColor','m', ...
        'DisplayName','Upper-left: u=0');
end


axis equal; box on; xlabel('x'); ylabel('y');
title(sprintf('Fig. 1  %s: nodes + Gauss points + knot spans + control points + BCs',cfg.title));
legend('Location','bestoutside');
hold off;
end

function plotFigure2_DeformedComparison(M,U,cfg,D)
uNum = U(M.idu); vNum = U(M.idv);
exN  = exactField(M.node_xy,cfg,D);
magAll = [hypot(uNum,vNum); hypot(exN.u,exN.v)];
magMax = max(magAll);
geomSize = max([max(M.node_xy(:,1))-min(M.node_xy(:,1)), max(M.node_xy(:,2))-min(M.node_xy(:,2)), 1]);
if magMax > 0
    sf = 0.08*geomSize/magMax;
else
    sf = 1.0;
end
xyUnd = M.node_xy;
xyNum = xyUnd + sf*[uNum vNum];
xyEx  = xyUnd + sf*[exN.u exN.v];

figure(2); clf; set(gcf,'Color','w','Name',[cfg.case_id ' Fig2 Deformed comparison']); hold on;
plotBoundaryState(M,cfg,D,[],sf,'undeformed');
scatter(xyUnd(:,1),xyUnd(:,2),22,0.55*[1 1 1],'filled','DisplayName','Undeformed nodes');
scatter(xyEx(:,1),xyEx(:,2),28,'bx','LineWidth',1.3,'DisplayName','Exact deformed nodes');
scatter(xyNum(:,1),xyNum(:,2),24,'ro','LineWidth',1.0,'DisplayName','Numerical deformed nodes');
plotBoundaryState(M,cfg,D,U,sf,'numerical');
plotBoundaryState(M,cfg,D,zeros(size(U)),sf,'exact');
axis equal; box on; xlabel('x'); ylabel('y');
title(sprintf('Fig. 2  %s: undeformed + exact + numerical deformed shape (scale = %.3e)',cfg.title,sf));
legend('Location','bestoutside');
hold off;
end

function G = makeContourData(M,U,cfg,D,n)
G=cell(M.npatch,1);
for ip=1:M.npatch
    if strcmp(M.kind,'collapsed')
        av=linspace(1e-5,1,n);
    else
        av=linspace(0,1,n);
    end
    bv=linspace(0,1,n);
    [A,B]=meshgrid(av,bv);
    ab=[A(:),B(:)];
    num=evalAtPatch(M,ip,ab,U,cfg,D);
    ex =exactField(num.xy,cfg,D);
    Z=struct();
    Z.X=reshape(num.xy(:,1),size(A));
    Z.Y=reshape(num.xy(:,2),size(A));
    Z.u=reshape(num.u,size(A));
    Z.v=reshape(num.v,size(A));
    Z.umag=reshape(hypot(num.u,num.v),size(A));
    Z.sxx=reshape(num.stress(:,1),size(A));
    Z.sxy=reshape(num.stress(:,3),size(A));
    Z.syy=reshape(num.stress(:,2),size(A));
    Z.uEx=reshape(ex.u,size(A));
    Z.vEx=reshape(ex.v,size(A));
    Z.umagEx=reshape(hypot(ex.u,ex.v),size(A));
    Z.sxxEx=reshape(ex.stress(:,1),size(A));
    Z.sxyEx=reshape(ex.stress(:,3),size(A));
    Z.syyEx=reshape(ex.stress(:,2),size(A));
    Z.eu=abs(Z.u-Z.uEx);
    Z.ev=abs(Z.v-Z.vEx);
    Z.eumag=abs(Z.umag-Z.umagEx);
    Z.esxx=abs(Z.sxx-Z.sxxEx);
    Z.esxy=abs(Z.sxy-Z.sxyEx);
    Z.esyy=abs(Z.syy-Z.syyEx);
    G{ip}=Z;
end
end

% function plotFigure3_DisplacementContours(G,M,cfg)
% figure(3); clf; set(gcf,'Color','w','Name',[cfg.case_id ' Fig3 displacement contours']);
% plotContourPanel(G,M,cfg, ...
%     {'u','v','umag'; 'uEx','vEx','umagEx'}, ...
%     {'Numerical u [m]','Numerical v [m]','Numerical |u| [m]'; ...
%      'Exact u [m]','Exact v [m]','Exact |u| [m]'}, ...
%     'Fig. 3  Displacement contours');
% end

function plotFigure3_DisplacementContours(G,M,cfg)

figure(3); clf;

set(gcf,'Color','w', ...
    'Name','N-RPIM displacement contours');

plotContourPanel(G,M,cfg, ...
    {'u','v','umag'; ...
     'uEx','vEx','umagEx'}, ...
    {'Numerical u [m]', ...
     'Numerical v [m]', ...
     'Numerical |u| [m]'; ...
     'Exact u [m]', ...
     'Exact v [m]', ...
     'Exact |u| [m]'}, ...
    'Displacement contours');

disp_clim = [ 0.00,0.10;
             -0.03,0.00;
              0.00,0.10];

disp_ticks = {0:0.02:0.10, ...
             -0.03:0.005:0, ...
              0:0.02:0.10};

for ir = 1:2
    for ic = 1:3

        ax = subplot(2,3,(ir-1)*3+ic);

        clim(ax,disp_clim(ic,:));

        cb = colorbar(ax);
        cb.FontSize = cfg.colorbar_fontsize;
        cb.Ticks = disp_ticks{ic};

    end
end

end


% function plotFigure4_StressContours(G,M,cfg)
% figure(4); clf; set(gcf,'Color','w','Name',[cfg.case_id ' Fig4 stress contours']);
% plotContourPanel(G,M,cfg, ...
%     {'sxx','sxy','syy'; 'sxxEx','sxyEx','syyEx'}, ...
%     {'Numerical \sigma_{xx} [Pa]','Numerical \tau_{xy} [Pa]','Numerical \sigma_{yy} [Pa]'; ...
%      'Exact \sigma_{xx} [Pa]','Exact \tau_{xy} [Pa]','Exact \sigma_{yy} [Pa]'}, ...
%     'Fig. 4  Stress contours');
% end


% function plotFigure4_StressContours(G,M,cfg)
% 
%     figure(4); clf;
%     set(gcf,'Color','w', ...
%         'Name',[cfg.case_id ' Fig4 stress contours']);
% 
%     % Copy contour data for visualization only
%     Gplot = G;
% 
%     for ip = 1:numel(G)
% 
%         Z = G{ip};
% 
%         % Round numerical stresses to nearest 10^5 Pa
%         Z.sxx = round(Z.sxx,-5);
%         Z.sxy = round(Z.sxy,-5);
%         Z.syy = round(Z.syy,-5);
% 
%         % Preserve exact stresses and original error fields
%         Gplot{ip} = Z;
% 
%     end
% 
%     plotContourPanel(Gplot,M,cfg, ...
%         {'sxx','sxy','syy'; ...
%          'sxxEx','sxyEx','syyEx'}, ...
%         {'Numerical \sigma_{xx} [Pa]', ...
%          'Numerical \tau_{xy} [Pa]', ...
%          'Numerical \sigma_{yy} [Pa]'; ...
%          'Exact \sigma_{xx} [Pa]', ...
%          'Exact \tau_{xy} [Pa]', ...
%          'Exact \sigma_{yy} [Pa]'}, ...
%         'Fig. 4  Stress contours (rounded for display)');
% 
% end

function plotFigure4_StressContours(G,M,cfg)

figure(4); clf;

set(gcf,'Color','w', ...
    'Name','N-RPIM stress contours');

%% Original numerical stresses without rounding

plotContourPanel(G,M,cfg, ...
    {'sxx','syy','sxy'; ...
     'sxxEx','syyEx','sxyEx'}, ...
    {'Numerical \sigma_{xx} [Pa]', ...
     'Numerical \sigma_{yy} [Pa]', ...
     'Numerical \tau_{xy} [Pa]'; ...
     'Exact \sigma_{xx} [Pa]', ...
     'Exact \sigma_{yy} [Pa]', ...
     'Exact \tau_{xy} [Pa]'}, ...
    'Stress contours');


%% Fixed stress colorbar limits

stress_clim = [0,120000;
               -3000,3000;
               -3000,3000];

stress_ticks = {0:40000:120000, ...
                -3000:1500:3000, ...
                -3000:1500:3000};


%% Apply identical colorbars to numerical and exact results

for ir = 1:2
    for ic = 1:3

        ax = subplot(2,3,(ir-1)*3+ic);

        clim(ax,stress_clim(ic,:));

        colormap(ax,jet(256));

        cb = colorbar(ax);
        cb.FontSize = cfg.colorbar_fontsize;
        cb.Ticks = stress_ticks{ic};

    end
end

end

function plotFigure5_ErrorContours(G,M,cfg)
figure(5); clf; set(gcf,'Color','w','Name',[cfg.case_id ' Fig5 absolute error contours']);
plotContourPanel(G,M,cfg, ...
    {'eu','ev','eumag'; 'esxx','esxy','esyy'}, ...
    {'|u-u_{exact}| [m]','|v-v_{exact}| [m]','||u|-|u|_{exact}| [m]'; ...
     '|\sigma_{xx}-\sigma_{xx}^{exact}| [Pa]','|\tau_{xy}-\tau_{xy}^{exact}| [Pa]','|\sigma_{yy}-\sigma_{yy}^{exact}| [Pa]'}, ...
    'Fig. 5  Absolute error contours');
end
% 
% function plotContourPanel(G,M,cfg,fieldMap,titleMap,mainTitle)
% for ir = 1:2
%     for ic = 1:3
%         subplot(2,3,(ir-1)*3+ic); hold on;
%         fld = fieldMap{ir,ic};
%         for ip = 1:numel(G)
%             Z = G{ip};
%             surf(Z.X,Z.Y,Z.(fld),'EdgeColor','none','FaceColor','interp');
%         end
%         view(2); axis equal tight; box on; colorbar;
%         xlabel('x'); ylabel('y');
%         title(titleMap{ir,ic},'Interpreter','tex');
%         plotPhysicalBoundary(M,cfg,[0 0 0],1.0);
%         hold off;
%     end
% end
% sgtitle(sprintf('%s: %s (NDOF = %d)',cfg.title,mainTitle,M.ndof));
% colormap(jet);
% end

function plotContourPanel(G,M,cfg,fieldMap,titleMap,mainTitle)

axis_limits = [0 cfg.R];
axis_ticks  = 0:0.5:cfg.R;

for ir = 1:2
    for ic = 1:3
        subplot(2,3,(ir-1)*3+ic);
        hold on;
        fld = fieldMap{ir,ic};
        for ip = 1:numel(G)
            Z = G{ip};
            surf(Z.X,Z.Y,zeros(size(Z.X)),Z.(fld),'EdgeColor','none',  'FaceColor','interp');

        end

        view(2);
        colormap(gca,jet(256));
        plotPhysicalBoundary(M,cfg,[0 0 0],1.0);

        axis equal;box on;

        xlim(axis_limits);
        ylim(axis_limits);
        xticks(axis_ticks);
        yticks(axis_ticks);

        set(gca,'FontSize',cfg.axis_fontsize);
        xlabel('x [m]', 'FontSize',cfg.label_fontsize);
        ylabel('y [m]', 'FontSize',cfg.label_fontsize);
        title(titleMap{ir,ic}, 'Interpreter','tex',   'FontSize',cfg.title_fontsize);
        cb = colorbar;
        cb.FontSize = cfg.colorbar_fontsize;

        hold off;

    end
end

sgtitle(sprintf('N-RPIM - %s',mainTitle), ...
    'FontSize',cfg.title_fontsize);

end

function plotFigure6_CaseProbe(M,U,cfg,D,P)
figure(6); clf; set(gcf,'Color','w','Name',[cfg.case_id ' Fig6 benchmark comparison']);
switch cfg.case_kind
    case 'timoshenko'
        x=linspace(0,cfg.L,161)'; y=zeros(size(x)); ab=[x/cfg.L,(y-cfg.y0)/cfg.H];
        f=evalAtPatch(M,1,ab,U,cfg,D); ex=exactField(f.xy,cfg,D);
        subplot(1,2,1);
        plot(x,ex.v,'b-','LineWidth',1.8,'DisplayName','Exact'); hold on;
        plot(x,f.v,'ro-','MarkerSize',3,'DisplayName','Numerical');
        xlabel('x [m]'); ylabel('v(x,0) [m]'); title('Centreline displacement'); box on; legend('Location','best');
        subplot(1,2,2);
        plot(x,abs(f.v-ex.v),'k-','LineWidth',1.5); xlabel('x [m]'); ylabel('|error| [m]'); title('Centreline absolute error'); box on;
    case 'lame'
        subplot(2,2,1); plot(P.r,P.srEx,'b-','LineWidth',1.8); hold on; plot(P.r,P.sr,'ro-','MarkerSize',3); xlabel('r'); ylabel('\sigma_r [Pa]'); title('Radial stress'); box on; legend('Exact','Numerical','Location','best');
        subplot(2,2,2); plot(P.r,P.stEx,'b-','LineWidth',1.8); hold on; plot(P.r,P.st,'ro-','MarkerSize',3); xlabel('r'); ylabel('\sigma_\theta [Pa]'); title('Hoop stress'); box on; legend('Exact','Numerical','Location','best');
        subplot(2,2,3); plot(P.r,abs(P.sr-P.srEx),'k-','LineWidth',1.5); xlabel('r'); ylabel('|error| [Pa]'); title('|\sigma_r error|'); box on;
        subplot(2,2,4); plot(P.r,abs(P.st-P.stEx),'k-','LineWidth',1.5); xlabel('r'); ylabel('|error| [Pa]'); title('|\sigma_\theta error|'); box on;
    case 'rotating'
        subplot(2,3,1); plot(P.r,P.urEx,'b-','LineWidth',1.8); hold on; plot(P.r,P.ur,'ro-','MarkerSize',3); xlabel('r'); ylabel('u_r [m]'); title('Radial displacement'); box on; legend('Exact','Numerical','Location','best');
        subplot(2,3,2); plot(P.r,P.srEx,'b-','LineWidth',1.8); hold on; plot(P.r,P.sr,'ro-','MarkerSize',3); xlabel('r'); ylabel('\sigma_r [Pa]'); title('Radial stress'); box on;
        subplot(2,3,3); plot(P.r,P.stEx,'b-','LineWidth',1.8); hold on; plot(P.r,P.st,'ro-','MarkerSize',3); xlabel('r'); ylabel('\sigma_\theta [Pa]'); title('Hoop stress'); box on;
        subplot(2,3,4); plot(P.r,abs(P.ur-P.urEx),'k-','LineWidth',1.5); xlabel('r'); ylabel('|error| [m]'); title('|u_r error|'); box on;
        subplot(2,3,5); plot(P.r,abs(P.sr-P.srEx),'k-','LineWidth',1.5); xlabel('r'); ylabel('|error| [Pa]'); title('|\sigma_r error|'); box on;
        subplot(2,3,6); plot(P.r,abs(P.st-P.stEx),'k-','LineWidth',1.5); xlabel('r'); ylabel('|error| [Pa]'); title('|\sigma_\theta error|'); box on;
    case 'kirsch'
        subplot(1,2,1);
        plot(P.theta,P.stEx,'b-','LineWidth',1.8,'DisplayName','Exact'); hold on;
        plot(P.theta,P.st,'ro-','MarkerSize',3,'DisplayName','Numerical');
        yline(3,'k--','DisplayName','K_t = 3');
        xlabel('\theta [deg]'); ylabel('\sigma_\theta / T_x'); title('Hole hoop-stress distribution'); legend('Location','best'); box on;
        subplot(1,2,2);
        plot(P.theta,abs(P.st-P.stEx),'k-','LineWidth',1.5);
        xlabel('\theta [deg]'); ylabel('|error|'); title('Absolute error along hole boundary'); box on;
    otherwise
        exN = exactField(M.node_xy,cfg,D);
        u = U(M.idu); v = U(M.idv);
        subplot(1,2,1);
        plot(exN.u,u,'bo','MarkerSize',4,'MarkerFaceColor','b'); hold on;
        ax = axis; mn=min([ax(1),ax(3)]); mx=max([ax(2),ax(4)]); plot([mn mx],[mn mx],'k--');
        xlabel('Exact u [m]'); ylabel('Numerical u [m]'); title('Node-by-node comparison for u'); axis equal; box on;
        subplot(1,2,2);
        plot(exN.v,v,'ro','MarkerSize',4,'MarkerFaceColor','r'); hold on;
        ax = axis; mn=min([ax(1),ax(3)]); mx=max([ax(2),ax(4)]); plot([mn mx],[mn mx],'k--');
        xlabel('Exact v [m]'); ylabel('Numerical v [m]'); title('Node-by-node comparison for v'); axis equal; box on;
end
sgtitle(sprintf('%s: Fig. 6  Additional benchmark comparison',cfg.title));
end

function plotFigure7_VerificationSummary(eU,eS,eEn,eSE,res,rcK,M,cfg,ng)
figure(7); clf; set(gcf,'Color','w','Name',[cfg.case_id ' Fig7 summary']);
subplot(1,2,1);
vals = [eU eS eEn eSE res max(rcK,eps)];
bar(vals); set(gca,'YScale','log','XTick',1:6, ...
    'XTickLabel',{'eU','eS','eEn','eSE','res','rcond'});
ylabel('Magnitude'); title('Verification metrics'); grid on;
subplot(1,2,2); axis off;
text(0.00,0.95,sprintf('Case: %s',cfg.case_id),'FontWeight','bold');
text(0.00,0.87,sprintf('Title: %s',cfg.title),'Interpreter','none');
text(0.00,0.77,sprintf('Nodes = %d, NDOF = %d',M.nn,M.ndof));
text(0.00,0.69,sprintf('Requested ng = %d, active ng = %d',cfg.ng_req,ng));
text(0.00,0.61,sprintf('Field parameters: qMQ = %.2f, alpha_c = %.2f',cfg.qMQ,cfg.alpha_c));
text(0.00,0.53,sprintf('rcond(Kff) = %.3e',rcK));
text(0.00,0.45,sprintf('Residual = %.3e',res));
text(0.00,0.33,'Interpretation:');
text(0.03,0.25,'- Lower eU / eS / eEn / eSE is better.');
text(0.03,0.18,'- Higher rcond(Kff) generally indicates a safer solve.');
text(0.03,0.11,'- Compare Fig. 3, Fig. 4 and Fig. 5 together, not individually.');
sgtitle(sprintf('%s: Fig. 7  Accuracy and performance summary',cfg.title));
end

function plotKnotSpans(M,col,lw,varargin)
for ip = 1:M.npatch
    P = M.pat(ip);
    ua = unique(P.knotA); ub = unique(P.knotB);
    for k = 1:numel(ua)
        s = linspace(0,1,81)'; ab = [ua(k)*ones(size(s)) s]; xy = geomXY(P,ab);
        if ip==1 && k==1
            plot(xy(:,1),xy(:,2),'-','Color',col,'LineWidth',lw,varargin{:});
        else
            plot(xy(:,1),xy(:,2),'-','Color',col,'LineWidth',lw,'HandleVisibility','off');
        end
    end
    for k = 1:numel(ub)
        s = linspace(0,1,81)'; ab = [s ub(k)*ones(size(s))]; xy = geomXY(P,ab);
        plot(xy(:,1),xy(:,2),'-','Color',col,'LineWidth',lw,'HandleVisibility','off');
    end
end
end

function annotateBoundaryConditions(M,cfg,D)
seg = externalSegments(M,cfg);
rolesDone = cell(0,1);
for k = 1:numel(seg)
    if any(strcmp(rolesDone,seg(k).role)), continue; end
    rolesDone{end+1,1} = seg(k).role; %#ok<AGROW>
    ab = sidePoints(seg(k).side,0.5);
    [xy,dRda,dRdb] = geomEval(M.pat(seg(k).ip),ab);
    [~,n] = sideTangentNormal(seg(k).side,dRda(1,:),dRdb(1,:),M.pat(seg(k).ip));
    lab = boundaryLabel(seg(k).role,cfg);
    offs = 0.08*max([range(M.node_xy(:,1)), range(M.node_xy(:,2)), 1])*n;
    text(xy(1,1)+offs(1),xy(1,2)+offs(2),lab,'FontSize',8, ...
        'BackgroundColor','w','Margin',2,'HorizontalAlignment','center');
end
end

function lab = boundaryLabel(role,cfg)


% Special labels for Type C constant-strain patch test
if strcmp(cfg.family,'qdisc1') && ...
        strcmp(cfg.case_kind,'constant')

    switch role
        case 'xaxis'
            lab = 'x-axis: zero traction';
        case 'yaxis'
            lab = 'y-axis: exact traction';
        case 'rim'
            lab = 'outer arc: exact traction';
        otherwise
            lab = role;
    end
    return;
end


switch cfg.case_kind
    case {'constant','shear'}
        switch cfg.family
            case 'rect',      ebcRole='left';
            case 'qann',      ebcRole='inner';
            case {'qdisc1','qdisc3'}, ebcRole='xaxis';
            case 'platehole', ebcRole='bottom';
            otherwise, ebcRole='';
        end
        if strcmp(role,ebcRole)
            lab = sprintf('%s: essential BC, exact u and v',role);
        else
            lab = sprintf('%s: natural BC, exact traction',role);
        end
    case 'timoshenko'
        switch role
            case 'left',   lab='left: clamp, exact u and v';
            case 'right',  lab='right: end traction from beam solution';
            otherwise,     lab=[role ': traction free'];
        end
    case 'lame'
        switch role
            case 'theta0',   lab='theta = 0: symmetry, v = 0';
            case 'theta90',  lab='theta = 90 deg: symmetry, u = 0';
            case 'inner',    lab=sprintf('inner: pressure p_i = %.3e Pa',cfg.pi);
            case 'outer',    lab=sprintf('outer: pressure p_o = %.3e Pa',cfg.po);
            otherwise,       lab=role;
        end
    case 'rotating'
        switch role
            case 'xaxis', lab='x-axis: symmetry, v = 0';
            case 'yaxis', lab='y-axis: symmetry, u = 0';
            case 'rim',   lab='rim: traction free';
            otherwise,    lab=role;
        end
    case 'kirsch'
        switch cfg.family
            case 'platehole'
                switch role
                    case 'bottom', lab='bottom: symmetry, v = 0';
                    case 'left',   lab='left: symmetry, u = 0';
                    case 'right',  lab='right: exact far-field traction';
                    case 'top',    lab='top: exact far-field traction';
                    case 'hole',   lab='hole: traction free';
                    otherwise,     lab=role;
                end
            otherwise
                lab=role;
        end
    otherwise
        lab=role;
end
end

function plotBoundaryState(M,cfg,D,U,sf,mode)
for k=1:numel(M.seg)
    s=linspace(0,1,81)'; ab=sidePoints(M.seg(k).side,s); xy=geomXY(M.pat(M.seg(k).ip),ab);
    switch mode
        case 'undeformed'
            plot(xy(:,1),xy(:,2),'-','Color',0.65*[1 1 1],'LineWidth',1.2,'HandleVisibility','off');
        case 'numerical'
            f=evalAtPatch(M,M.seg(k).ip,ab,U,cfg,D);
            plot(f.xy(:,1)+sf*f.u,f.xy(:,2)+sf*f.v,'r-','LineWidth',1.0,'HandleVisibility','off');
            idm = 1:6:numel(s);
            plot(f.xy(idm,1)+sf*f.u(idm),f.xy(idm,2)+sf*f.v(idm),'ro','MarkerSize',3,'HandleVisibility','off');
        case 'exact'
            ex=exactField(xy,cfg,D);
            idm = 1:6:numel(s);
            plot(xy(idm,1)+sf*ex.u(idm),xy(idm,2)+sf*ex.v(idm),'bx','MarkerSize',4,'LineWidth',1.0,'HandleVisibility','off');
    end
end
end

function plotPhysicalBoundary(M,cfg,col,lw)
for k=1:numel(M.seg)
    s=linspace(0,1,121)'; ab=sidePoints(M.seg(k).side,s); xy=geomXY(M.pat(M.seg(k).ip),ab);
    if isnumeric(col) && numel(col)==3
        plot(xy(:,1),xy(:,2),'-','Color',col,'LineWidth',lw,'HandleVisibility','off');
    else
        plot(xy(:,1),xy(:,2),col,'LineWidth',lw,'HandleVisibility','off');
    end
end
end

function plotInterfaces(M,cfg,col,lw)
for k=1:numel(M.intf)
    s=linspace(0,1,121)'; ab=sidePoints(M.intf(k).side1,s); xy=geomXY(M.pat(M.intf(k).ip1),ab);
    if isnumeric(col) && numel(col)==3
        plot(xy(:,1),xy(:,2),'-','Color',col,'LineWidth',lw, ...
            'DisplayName',sprintf('Patch interface %d',k));
    else
        plot(xy(:,1),xy(:,2),col,'LineWidth',lw, ...
            'DisplayName',sprintf('Patch interface %d',k));
    end
end
end

function seg = externalSegments(M,cfg)
seg=struct('name',{},'ip',{},'side',{},'role',{});
switch cfg.family
    case 'rect'
        seg=[S('bottom',1,'b0','bottom'),S('right',1,'a1','right'),S('top',1,'b1','top'),S('left',1,'a0','left')];
    case 'qann'
        seg=[S('theta0',1,'b0','theta0'),S('outer',1,'a1','outer'),S('theta90',1,'b1','theta90'),S('inner',1,'a0','inner')];
    case 'qdisc1'
        seg=[S('xaxis',1,'b0','xaxis'),S('rim',1,'a1','rim'),S('yaxis',1,'b1','yaxis')];
    case 'qdisc3'
        seg=[S('xaxis-central',1,'b0','xaxis'),S('xaxis-outer',2,'b0','xaxis'), ...
             S('rim-lower',2,'a1','rim'),S('rim-upper',3,'a1','rim'), ...
             S('yaxis-outer',3,'b1','yaxis'),S('yaxis-central',1,'a0','yaxis')];
    case 'platehole'
        seg=[S('bottom',1,'b0','bottom'),S('right',1,'a1','right'), ...
             S('top',2,'a1','top'),S('left',2,'b1','left'), ...
             S('hole-lower',1,'a0','hole'),S('hole-upper',2,'a0','hole')];
end
end

function q = S(name,ip,side,role)
q=struct('name',name,'ip',ip,'side',side,'role',role);
end

function I = interfacePairs(M,cfg)
I=struct('ip1',{},'side1',{},'ip2',{},'side2',{},'reverse',{});
if strcmp(cfg.family,'platehole')
    I=IP(1,'b1',2,'b0',false);
elseif strcmp(cfg.family,'qdisc3')
    I=[IP(1,'a1',2,'a0',false),IP(1,'b1',3,'a0',true),IP(2,'b1',3,'b0',false)];
end
end

function q = IP(ip1,s1,ip2,s2,rev)
q=struct('ip1',ip1,'side1',s1,'ip2',ip2,'side2',s2,'reverse',rev);
end

function ab = sidePoints(side,s)
s=s(:); z=zeros(size(s)); o=ones(size(s));
switch side
    case 'a0', ab=[z s];
    case 'a1', ab=[o s];
    case 'b0', ab=[s z];
    case 'b1', ab=[s o];
    otherwise, error('Unknown side %s',side);
end
end

function [tg,n] = sideTangentNormal(side,dRda,dRdb,P)
if side(1)=='a', tg=dRdb*P.cpw(:,1:2); else, tg=dRda*P.cpw(:,1:2); end
switch side
    case {'a0','b1'}, nv=[-tg(2),tg(1)];
    case {'a1','b0'}, nv=[ tg(2),-tg(1)];
end
n=nv/norm(nv);
end

function [xy,dRda,dRdb] = geomEval(P,ab)
[R,dRda,dRdb]=NURBS_SF(ab,P.cpw,P.p,P.q,P.knotA,P.knotB);
xy=R*P.cpw(:,1:2);
end

function xy = geomXY(P,ab)
[R,~,~]=NURBS_SF(ab,P.cpw,P.p,P.q,P.knotA,P.knotB);
xy=R*P.cpw(:,1:2);
end

function P = makeHolePatches(a,Lx,Ly,thc)
P(1)=makeHolePatch(a,0,thc,[Lx 0],[Lx Ly]);
P(2)=makeHolePatch(a,thc,pi/2,[Lx Ly],[0 Ly]);
end

function P = makeHolePatch(a,th0,th1,Po0,Po1)
dth=th1-th0; thm=.5*(th0+th1); wm=cos(.5*dth);
Pi0=a*[cos(th0) sin(th0)]; Pim=(a/wm)*[cos(thm) sin(thm)]; Pi1=a*[cos(th1) sin(th1)];
Pom=.5*(Po0+Po1);
P.cpw=[Pi0 1;Po0 1;Pim wm;Pom wm;Pi1 1;Po1 1];
P.p=1;P.q=2;P.knotA=[0 0 1 1];P.knotB=[0 0 0 1 1 1];
end

function xy = plateHoleMapQ(q,P)
xy=zeros(size(q)); lo=q(:,2)<=0;
ids=find(lo); if ~isempty(ids), ab=[(q(ids,1)+1)/2,q(ids,2)+1]; xy(ids,:)=geomXY(P(1),ab); end
ids=find(~lo); if ~isempty(ids), ab=[(q(ids,1)+1)/2,q(ids,2)]; xy(ids,:)=geomXY(P(2),ab); end
end

function q = holeAB2Q(ab,ip)
q1=2*ab(:,1)-1;
if ip==1, q2=ab(:,2)-1; else, q2=ab(:,2); end
q=[q1 q2];
end

function P = makeDisc3Patches(R,c)
w=cos(pi/8); m=R*tan(pi/8); d=R/sqrt(2); wa=[1 w 1];
% P1 central square.
xv=[0 c/2 c]; yv=[0 c/2 c]; B=zeros(9,2); W=zeros(9,1); id=0;
for jb=1:3, for ia=1:3, id=id+1; B(id,:)=[xv(ia) yv(jb)]; W(id)=wa(ia)*wa(jb); end, end
P(1).cpw=[B W]; P(1).p=2; P(1).q=2; P(1).knotA=[0 0 0 1 1 1]; P(1).knotB=[0 0 0 1 1 1];
% P2 lower outer.
inner=[c 0;c c/2;c c]; outer=[R 0;R m;d d]; B=zeros(6,2);W=zeros(6,1);id=0;
for jb=1:3, for ia=1:2, id=id+1; if ia==1,B(id,:)=inner(jb,:);else,B(id,:)=outer(jb,:);end; W(id)=wa(jb); end,end
P(2).cpw=[B W];P(2).p=1;P(2).q=2;P(2).knotA=[0 0 1 1];P(2).knotB=[0 0 0 1 1 1];
% P3 upper outer; b direction reversed so det(J)>0.
inner=[c c;c/2 c;0 c]; outer=[d d;m R;0 R]; B=zeros(6,2);W=zeros(6,1);id=0;
for jb=1:3, for ia=1:2, id=id+1; if ia==1,B(id,:)=inner(jb,:);else,B(id,:)=outer(jb,:);end; W(id)=wa(jb); end,end
P(3).cpw=[B W];P(3).p=1;P(3).q=2;P(3).knotA=[0 0 1 1];P(3).knotB=[0 0 0 1 1 1];
end

function [q,H] = chart3(ip,ab,cbar)
dbar=1/sqrt(2);
switch ip
    case 1, Q=[0 0;cbar 0;0 cbar;cbar cbar];
    case 2, Q=[cbar 0;1 0;cbar cbar;dbar dbar];
    case 3, Q=[cbar cbar;dbar dbar;0 cbar;0 1];
end
a=ab(:,1);b=ab(:,2); q=zeros(size(ab)); H=zeros(size(ab,1),2,2);
for k=1:size(ab,1)
    aa=a(k);bb=b(k);
    al=(1-aa)*(1-bb);be=aa*(1-bb);ga=(1-aa)*bb;de=aa*bb;
    ze=al*Q(1,:)+be*Q(2,:)+ga*Q(3,:)+de*Q(4,:);
    za=(1-bb)*(Q(2,:)-Q(1,:))+bb*(Q(4,:)-Q(3,:));
    zb=(1-aa)*(Q(3,:)-Q(1,:))+aa*(Q(4,:)-Q(2,:));
    q(k,:)=2*ze-1;
    H(k,1,1)=2*za(1); H(k,1,2)=2*za(2);
    H(k,2,1)=2*zb(1); H(k,2,2)=2*zb(2);
end
end

function [xy,map] = mergeNodes(raw,tol)
xy=zeros(0,2); map=zeros(size(raw,1),1);
for i=1:size(raw,1)
    if isempty(xy), xy=raw(i,:); map(i)=1; continue; end
    d=hypot(xy(:,1)-raw(i,1),xy(:,2)-raw(i,2));
    [dm,id]=min(d);
    if dm<=tol, map(i)=id; else, xy(end+1,:)=raw(i,:); map(i)=size(xy,1); end %#ok<AGROW>
end
end

function [Ri,dRda,dRdb] = NURBS_SF(points,cpw,p,q,ka,kb)
[Ns,dNs,dNb]=Bspline(points,p,q,ka,kb); w=cpw(:,3); np=size(points,1); nc=size(cpw,1);
Ri=zeros(np,nc);dRda=Ri;dRdb=Ri;
for i=1:np
    W=Ns(i,:)*w; Wa=dNs(i,:)*w; Wb=dNb(i,:)*w;
    Ri(i,:)=(Ns(i,:).*w')/W;
    dRda(i,:)=w'.*(dNs(i,:)*W-Ns(i,:)*Wa)/(W^2);
    dRdb(i,:)=w'.*(dNb(i,:)*W-Ns(i,:)*Wb)/(W^2);
end
end

function [Ns,dNs,dNb] = Bspline(points,p,q,ka,kb)
np=size(points,1); na=length(ka)-p-1; nb=length(kb)-q-1;
Ns=zeros(np,na*nb);dNs=Ns;dNb=Ns;
for k=1:np
    [A,dA]=Basis(points(k,1),p,ka); [B,dB]=Basis(points(k,2),q,kb);
    ia=sum(ka(1:end-p-1)<=points(k,1)); ib=sum(kb(1:end-q-1)<=points(k,2));
    A=A(:,ia);dA=dA(:,ia);B=B(:,ib);dB=dB(:,ib);
    T=A*B';Ta=dA*B';Tb=A*dB';
    Ns(k,:)=T(:)';dNs(k,:)=Ta(:)';dNb(k,:)=Tb(:)';
end
end

function [Nall,dNall] = Basis(x,p,kv)
nk=length(kv); ncp=nk-p-1; N=zeros(ncp+1,p+1,nk);dN=N;
N(p+1:ncp,1,p+1:ncp)=eye(ncp-p);
for level=2:p+1
    degree=level-1;i=1:ncp;
    num1=x-kv(i)';num2=kv(i+degree+1)'-x;
    den1=(kv(i+degree)-kv(i))';den2=(kv(i+degree+1)-kv(i+1))';
    t1=num1./den1;t2=num2./den2;t1(den1==0)=0;t2(den2==0)=0;
    d1=degree./den1;d2=-degree./den2;d1(den1==0)=0;d2(den2==0)=0;
    N(i,level,:)=t1.*N(i,level-1,:)+t2.*N(i+1,level-1,:);
    dN(i,level,:)=d1.*N(i,level-1,:)+d2.*N(i+1,level-1,:);
end
Nall=squeeze(N(1:end-1,p+1,:));dNall=squeeze(dN(1:end-1,p+1,:));
end

function [Nx,dNx,dNy,rcG] = RPIM_SF(points,nodes,qMQ,alpha_c,dc,pd)
nn=size(nodes,1);np=size(points,1);xn=nodes(:,1);yn=nodes(:,2);npol=(pd+1)^2;
Pnode=zeros(nn,npol);col=0;
for j=0:pd,for i=0:pd,col=col+1;Pnode(:,col)=xn.^i.*yn.^j;end,end
x=points(:,1);y=points(:,2);P=zeros(np,npol);Px=P;Py=P;col=0;
for j=0:pd,for i=0:pd
    col=col+1;P(:,col)=x.^i.*y.^j;
    if i>0,Px(:,col)=i*x.^(i-1).*y.^j;end
    if j>0,Py(:,col)=j*x.^i.*y.^(j-1);end
end,end
c0=alpha_c*dc;R0=zeros(nn);R=zeros(nn,np);Rx=R;Ry=R;
for j=1:nn
    dx=nodes(j,1)-xn;dy=nodes(j,2)-yn;s2=dx.^2+dy.^2+c0^2;R0(:,j)=s2.^qMQ;
end
for k=1:np
    dx=points(k,1)-xn;dy=points(k,2)-yn;s2=dx.^2+dy.^2+c0^2;
    R(:,k)=s2.^qMQ;fac=2*qMQ*s2.^(qMQ-1);Rx(:,k)=fac.*dx;Ry(:,k)=fac.*dy;
end
G=[R0 Pnode;Pnode' zeros(npol)];rcG=rcond(G);
if rcG<1e-14, warning('RPIM interpolation matrix poorly conditioned: rcond(G)=%.3e',rcG); end
C=[R' P]/G;Cx=[Rx' Px]/G;Cy=[Ry' Py]/G;
Nx=C(:,1:nn);dNx=Cx(:,1:nn);dNy=Cy(:,1:nn);
end

function [xg,wg] = Gauss2D(xr,yr,n)
[x,wx]=Gauss1D(xr(1),xr(2),n);[y,wy]=Gauss1D(yr(1),yr(2),n);
xg=zeros(n*n,2);wg=zeros(n*n,1);k=0;
for j=1:n,for i=1:n,k=k+1;xg(k,:)=[x(i) y(j)];wg(k)=wx(i)*wy(j);end,end
end

function [x,w] = Gauss1D(a,b,n)
if n==1,xi=0;wi=2;else
    beta=sqrt(1./(4-1./(1:n-1).^2));J=diag(beta,1)+diag(beta,-1);[V,D]=eig(J);[xi,id]=sort(diag(D));V=V(:,id);wi=2*(V(1,:)').^2;
end
x=.5*(a+b)+.5*(b-a)*xi;w=.5*(b-a)*wi;
end
