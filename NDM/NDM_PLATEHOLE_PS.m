% ========================================================================
% File    : NDM_PLATEHOLE_PS.m
% Project : NDM 2.0 - 2D Plane-Stress Standalone Benchmarks
% Case    : Two-Patch Quarter Plate with a Circular Hole, Kirsch Benchmark
%
% Method  : NURBS-Divergence-Meshless (NDM) Method
% Geometry: Exact regular 2-patch NURBS quarter plate with a circular hole
%           (P1 spans theta=0..pi/4, P2 spans theta=pi/4..pi/2)
% Field   : Moving Least Squares (MLS) approximation, cubic basis,
%           geometry-pulled formulation, in a single topology-consistent
%           global parametric chart chi spanning both patches
%
% Coordinates:
%   Natural space         : (xi,eta)
%   Patch-local parametric: (a,b)
%   Global chart           : chi = P1:(a,b), P2:(a,1+b)
%   Physical space          : (x,y)
%
% Naming convention:
%   NDMMLS_PS_<Geometry>_<Case>.m
%
% Revision        : Parametric-native MLS repeat benchmark (24/08/2026)
%                   All pre-solve steps (2-patch geometry, topology
%                   merge, MLS setup, verification audits, K and F
%                   assembly) are inlined in the main script, matching
%                   the rest of the NDM benchmark family. Only low-level
%                   math primitives (NURBS evaluation, global-chart MLS
%                   shape functions, side mapping) and post-solve
%                   recovery/reporting/plotting routines remain as local
%                   functions below MAIN.
%
% Formulation (Kirsch far-field-traction variant):
%   - Same 2-patch geometry, global chart chi and geometry-pulled
%     normalized physical cubic MLS basis as the companion constant-
%     strain and pure-shear patch tests in this family.
%   - UNLIKE the patch tests, the exact reference field here is the
%     classical Kirsch plane-stress solution for a uniformly-tensioned
%     infinite plate with a circular hole - a NON-POLYNOMIAL field, so
%     this is a genuine approximation/convergence benchmark rather than
%     an exact cubic-reproduction test. Expect O(1e-2) relative errors,
%     not the ~1e-11 seen in the patch tests.
%   - Boundary conditions are SYMMETRY, not full displacement: v=0 on
%     the bottom (y=0) edge, u=0 on the left (x=0) edge. The hole is
%     TRACTION-FREE (unlike the patch tests, where it carries exact
%     traction). The outer right/top edges carry the analytical Kirsch
%     traction sigma_exact(x,y).n.
%   - In K assembly, the bottom and left sides remain part of the loop
%     (their tangential-equation row only, not both rows), since only
%     one displacement component is constrained on each symmetry edge -
%     the same convention used for the rotating-disk symmetry benchmarks
%     in this family.
%   - The NDM C-D-A-B-K construction remains explicit in MAIN, unchanged
%     from the other benchmarks in this family.
%
% Reference (Python v2, source script
% NDM_PS_PlateCircularHole_2Patch_Kirsch_v2p0_standard.py):
%   relative L2 u       : 3.114e-02
%   relative L2 v       : 9.983e-02
%   relative L2 stress  : 1.935e-01
%   algebraic residual  : 3.857e-11
%   note                : max hole hoop = 3.504551
% ========================================================================

clc; clear; close all;
show_plots = true;

%% ========================================================================
%  1. MATERIAL, GEOMETRY AND LOAD DATA
% ========================================================================
E  = 1.0e5;
nu = 0.25;
t  = 1.0;

Cm = (E/(1-nu^2))*[1,nu,0;
                   nu,1,0;
                   0,0,(1-nu)/2];

a0 = 0.4;                       % Hole radius [m]
L  = 1;                       % Outer quarter-plate half-width [m]
Tx = 1000;                       % Far-field uniaxial traction [Pa]

report_title = '2-PATCH PLATE WITH CIRCULAR HOLE KIRSCH BENCHMARK';

%% ========================================================================
%  2. EXACT TWO-PATCH NURBS GEOMETRY
%  P1 (lower-right): theta = 0..pi/4.  P2 (upper-left): theta = pi/4..pi/2.
%  Both patches are linear-in-a (radial), quadratic-in-b (circumferential),
%  with the exact circular hole on side 4 (a=0) and the exact outer square
%  edge on side 2 (a=1).
%
%  Patch-local side convention (each patch uses its own [0,1]x[0,1]):
%    S1: bottom (symmetry v=0), S2: outer (analytical traction),
%    S3: interface/top, S4: hole (traction-free)
% ========================================================================
w_corner = cos(pi/8);
t8 = tan(pi/8);
wa = [1,w_corner,1];

patches = struct('p',{},'q',{},'knot_a',{},'knot_b',{},'Bcp',{},'wcp',{}, ...
                  'node_ab',{},'node_xy',{},'cell_bounds',{});

% --- P1: lower-right patch, theta = 0..pi/4 ------------------------------
inner1 = [a0,0; a0,a0*t8; a0/sqrt(2),a0/sqrt(2)];
outer1 = [L,0; L,L/2; L,L];
Bcp1 = zeros(6,2);
wcp1 = zeros(6,1);
id = 0;
for jb = 1:3
    for ia = 1:2
        id = id+1;
        if ia == 1
            Bcp1(id,:) = inner1(jb,:);
        else
            Bcp1(id,:) = outer1(jb,:);
        end
        wcp1(id) = wa(jb);
    end
end
patches(1).p = 1; patches(1).q = 2;
patches(1).knot_a = [0 0 1 1];
patches(1).knot_b = [0 0 0 1 1 1];
patches(1).Bcp = Bcp1;
patches(1).wcp = wcp1;

% --- P2: upper-left patch, theta = pi/4..pi/2 ----------------------------
inner2 = [a0/sqrt(2),a0/sqrt(2); a0*t8,a0; 0,a0];
outer2 = [L,L; L/2,L; 0,L];
Bcp2 = zeros(6,2);
wcp2 = zeros(6,1);
id = 0;
for jb = 1:3
    for ia = 1:2
        id = id+1;
        if ia == 1
            Bcp2(id,:) = inner2(jb,:);
        else
            Bcp2(id,:) = outer2(jb,:);
        end
        wcp2(id) = wa(jb);
    end
end
patches(2).p = 1; patches(2).q = 2;
patches(2).knot_a = [0 0 1 1];
patches(2).knot_b = [0 0 0 1 1 1];
patches(2).Bcp = Bcp2;
patches(2).wcp = wcp2;

[gp,gw] = NDM_Gauss(5);
ng = 5;                         % Gauss points per active cell side

%% ========================================================================
%  3. DISCRETISATION AND TWO-PATCH TOPOLOGY MERGE
%  Raw parametric field nodes are generated on a uniform (a,b) grid within
%  each patch, mapped to the global chart chi (P1: chi=(a,b), P2:
%  chi=(a,1+b)), then merged by physical coincidence across the artificial
%  interface. A safety audit confirms every merged interface node carries
%  IDENTICAL chart coordinates from both patches. The shared interface
%  side (P1-S3/P2-S1) is marked inactive on both patches so it is never
%  double-integrated.
% ========================================================================
mx = 10;
my = 10;

all_ab = [];
all_xy = [];
all_chi = [];
raw_pid = [];
raw_lid = [];

for ip = 1:2
    a_range = [patches(ip).knot_a(patches(ip).p+1),patches(ip).knot_a(end-patches(ip).p)];
    b_range = [patches(ip).knot_b(patches(ip).q+1),patches(ip).knot_b(end-patches(ip).q)];

    [ag,bg] = meshgrid(linspace(a_range(1),a_range(2),mx+1), ...
                       linspace(b_range(1),b_range(2),my+1));
    ab = sortrows([ag(:),bg(:)],[2 1]);

    xy = zeros(size(ab));
    for i = 1:size(ab,1)
        [xy(i,1),xy(i,2)] = NURBS_Surface(ab(i,1),ab(i,2),patches(ip));
    end

    a_edges = linspace(a_range(1),a_range(2),mx+2);
    b_edges = linspace(b_range(1),b_range(2),my+2);
    cell_bounds = zeros((mx+1)*(my+1),4);
    id = 0;
    for j = 1:my+1
        for i = 1:mx+1
            id = id+1;
            cell_bounds(id,:) = [a_edges(i),a_edges(i+1),b_edges(j),b_edges(j+1)];
        end
    end

    patches(ip).node_ab = ab;
    patches(ip).node_xy = xy;
    patches(ip).cell_bounds = cell_bounds;

    n_local = size(xy,1);
    chi = Global_Chart(ip,ab(:,1),ab(:,2));

    all_ab = [all_ab;ab]; %#ok<AGROW>
    all_xy = [all_xy;xy]; %#ok<AGROW>
    all_chi = [all_chi;chi]; %#ok<AGROW>
    raw_pid = [raw_pid;repmat(ip,n_local,1)]; %#ok<AGROW>
    raw_lid = [raw_lid;(1:n_local)']; %#ok<AGROW>
end

merge_tol = 1e-10*L;
key = round(all_xy/merge_tol)*merge_tol;
[~,ia,ic] = unique(key,'rows','stable');

node_xy = all_xy(ia,:);
node_ab = all_ab(ia,:);
node_pid = raw_pid(ia);
node_chi = all_chi(ia,:);
nnode = size(node_xy,1);

%%%%% Calculate h for h-refinement graph %%%%%%%%%%%%%
% Average nearest-neighbour spacing of unique physical nodes
d_nearest = zeros(nnode,1);

for i = 1:nnode
    dx = node_xy(:,1) - node_xy(i,1);
    dy = node_xy(:,2) - node_xy(i,2);

    d = hypot(dx,dy);
    d(i) = Inf;                  % Exclude distance to itself
    d_nearest(i) = min(d);
end

h = mean(d_nearest);

% fprintf('mx = %d, my = %d, unique nodes = %d\n', mx,my,nnode);
% fprintf('Average nodal spacing h = %.8e m\n',h);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


% Safety audit: a physically merged interface node must own one global
% chart coordinate.
max_chart_node_mismatch = 0;
for ir = 1:size(all_xy,1)
    ig = ic(ir);
    max_chart_node_mismatch = max(max_chart_node_mismatch, ...
        norm(all_chi(ir,:)-node_chi(ig,:),inf));
end
if max_chart_node_mismatch > 1e-12
    error('Non-matching global chart coordinates at the patch interface.');
end

gcells = cell(nnode,1);
for gid = 1:nnode
    raws = find(ic==gid);
    subs = repmat(struct('patch',[],'local',[],'bounds',[],'active',[]),numel(raws),1);

    for k = 1:numel(raws)
        ir = raws(k);
        ip = raw_pid(ir);
        il = raw_lid(ir);

        subs(k).patch = ip;
        subs(k).local = il;
        subs(k).bounds = patches(ip).cell_bounds(il,:);
        subs(k).active = true(1,4);
    end

    pids = [subs.patch];

    if any(pids==1) && any(pids==2)
        i1 = find(pids==1,1); i2 = find(pids==2,1);
        subs(i1).active(3) = false;
        subs(i2).active(1) = false;
    end

    gcells{gid} = subs;
end

%% ========================================================================
%  4. MLS FIELD DEFINITION (GLOBAL CHART, GEOMETRY-PULLED NORMALIZED
%     PHYSICAL CUBIC BASIS)
% ========================================================================
mls.degree = 3;
mls.scale = 0.65;               % Stable full-rank baseline in unit chart domain
mls.node_chi = node_chi;
mls.node_xy = node_xy;
mls.Lref = L;

%% ========================================================================
%  5. EXACT KIRSCH SOLUTION AT FIELD NODES
%  Non-polynomial reference field: this is a true approximation benchmark,
%  not an exact-reproduction patch test.
% ========================================================================
[u_node_exact,v_node_exact,stress_exact,polar_exact] = ...
    Exact_Kirsch(node_xy(:,1),node_xy(:,2),E,nu,a0,Tx);

%% ========================================================================
%  6. VERIFICATION PRE-CHECKS
%  MLS reproduction audit (partition of unity, physical coordinate/
%  derivative reproduction, interface chart/shape-function/gradient
%  continuity) and exact-geometry audit (integrated quarter-plate-with-
%  hole area, hole-radius error, interface geometric mismatch).
% ========================================================================

% --- MLS reproduction and interface-continuity audit ---------------------
sf_max_partition_error = 0;
sf_max_xy_reproduction_error = 0;
sf_max_xy_derivative_error = 0;
sf_max_interface_chart_mismatch = 0;
sf_max_interface_sf_jump = 0;
sf_max_interface_grad_jump = 0;
sf_min_rcondA = inf;

xn = node_xy(:,1);
yn = node_xy(:,2);

for ip = 1:2
    for bb = linspace(0,1,13)
        for aa = linspace(0,1,13)
            [Nj,~,~,Nx,Ny,rcondA] = MLS_Global(aa,bb,ip,mls,patches(ip));
            [x,y] = NURBS_Surface(aa,bb,patches(ip));

            sf_min_rcondA = min(sf_min_rcondA,rcondA);
            sf_max_partition_error = max(sf_max_partition_error,abs(sum(Nj)-1));
            sf_max_xy_reproduction_error = max([sf_max_xy_reproduction_error, ...
                abs(Nj*xn-x),abs(Nj*yn-y)]);
            sf_max_xy_derivative_error = max([sf_max_xy_derivative_error, ...
                abs(Nx*xn-1),abs(Nx*yn),abs(Ny*xn),abs(Ny*yn-1)]);
        end
    end
end

for aa = linspace(0,1,51)
    chi1 = Global_Chart(1,aa,1);
    chi2 = Global_Chart(2,aa,0);

    [x1,y1] = NURBS_Surface(aa,1,patches(1));
    [x2,y2] = NURBS_Surface(aa,0,patches(2));

    N1 = MLS_Value(chi1,x1,y1,mls);
    N2 = MLS_Value(chi2,x2,y2,mls);

    [~,~,~,Nx1,Ny1,~] = MLS_Global(aa,1,1,mls,patches(1));
    [~,~,~,Nx2,Ny2,~] = MLS_Global(aa,0,2,mls,patches(2));

    sf_max_interface_chart_mismatch = max(sf_max_interface_chart_mismatch,norm(chi1-chi2,inf));
    sf_max_interface_sf_jump = max(sf_max_interface_sf_jump,norm(N1-N2,inf));
    sf_max_interface_grad_jump = max([sf_max_interface_grad_jump, ...
        norm(Nx1-Nx2,inf),norm(Ny1-Ny2,inf)]);
end

% --- Exact-geometry audit -----------------------------------------------
[gp9,gw9] = NDM_Gauss(9);
area_nurbs = 0;
min_geom_detJ = inf;

for ip = 1:2
    p = patches(ip);
    a_range = [p.knot_a(p.p+1),p.knot_a(end-p.p)];
    b_range = [p.knot_b(p.q+1),p.knot_b(end-p.q)];
    Ja = 0.5*(a_range(2)-a_range(1));
    Jb = 0.5*(b_range(2)-b_range(1));

    for ia = 1:numel(gp9)
        a = 0.5*((a_range(2)-a_range(1))*gp9(ia)+sum(a_range));

        for ib = 1:numel(gp9)
            b = 0.5*((b_range(2)-b_range(1))*gp9(ib)+sum(b_range));

            [~,~,xa,xb,ya,yb] = NURBS_Surface(a,b,p);
            detJ = xa*yb-xb*ya;

            area_nurbs = area_nurbs+detJ*gw9(ia)*gw9(ib)*Ja*Jb;
            min_geom_detJ = min(min_geom_detJ,detJ);
        end
    end
end

area_exact = L^2-pi*a0^2/4;
area_rel_error = abs(area_nurbs-area_exact)/area_exact;

err_hole = 0;
for ip = 1:2
    for b = linspace(0,1,301)
        [x,y] = NURBS_Surface(0,b,patches(ip));
        err_hole = max(err_hole,abs(hypot(x,y)-a0));
    end
end

interface_geom_mismatch = 0;
for a = linspace(0,1,301)
    [x1,y1] = NURBS_Surface(a,1,patches(1));
    [x2,y2] = NURBS_Surface(a,0,patches(2));
    interface_geom_mismatch = max(interface_geom_mismatch,hypot(x1-x2,y1-y2));
end

%% ========================================================================
%  7. NDM GLOBAL MATRIX K
%  Assembly loops over composite (merged) field nodes. bid=2 (outer edge),
%  bid=3 (outer edge) and bid=5 (hole) are excluded entirely (natural
%  traction or traction-free, assembled/omitted in Section 8). bid=1
%  (bottom) and bid=4 (left/top of P2, the y-axis symmetry side) remain
%  IN the K loop, but with the row of the constrained displacement
%  component zeroed out of the side integral, since only one component
%  (v on the bottom, u on the left) is essential.
% ========================================================================
tic_assembly = tic;

K = zeros(2*nnode,2*nnode);
min_rcondA = sf_min_rcondA;
min_K_detJ = inf;
k_count = 0;

k0 = E/(1-nu^2);
k1 = (1-nu)/2;
side_sign = [+1,+1,-1,-1];

for i = 1:nnode
    subs = gcells{i};
    rows_i = [i,nnode+i];

    for ss = 1:numel(subs)
        ip = subs(ss).patch;
        cb = subs(ss).bounds;
        p = patches(ip);

        for side = 1:4
            if ~subs(ss).active(side)
                continue
            end

            bid = Boundary_ID(ip,side,cb);
            if any(bid==[2,3,5])
                continue
            end

            for ig = 1:ng
                [a,b,Jsn] = Side_Map(cb,side,gp(ig));
                [~,~,xa,xb,ya,yb] = NURBS_Surface(a,b,p);

                detJ = xa*yb-xb*ya;
                if detJ <= 0
                    error('Non-positive NURBS Jacobian detected: detJ = %.3e',detJ);
                end

                [~,dNda,dNdb,~,~,rcondA] = MLS_Global(a,b,ip,mls,p);
                min_rcondA = min(min_rcondA,rcondA);
                min_K_detJ = min(min_K_detJ,detJ);
                k_count = k_count+1;

                C = dNda*yb-dNdb*ya;
                D = dNda*xb-dNdb*xa;

                A = (k0/detJ)*[ ...
                     C*ya+k1*D*xa, -nu*D*ya-k1*C*xa;
                    -k1*D*ya-nu*C*xa, k1*C*ya+D*xa ];

                B = (k0/detJ)*[ ...
                     C*yb+k1*D*xb, -nu*D*yb-k1*C*xb;
                    -k1*D*yb-nu*C*xb, k1*C*yb+D*xb ];

                if side==1 || side==3
                    Q = side_sign(side)*A;
                else
                    Q = side_sign(side)*B;
                end

                % Symmetry sides: zero out the constrained component's row.
                if bid == 1
                    Q(1,:) = 0;
                elseif bid == 4
                    Q(2,:) = 0;
                end

                K(rows_i,:) = K(rows_i,:)+t*gw(ig)*Jsn*Q;
            end
        end
    end
end

%% ========================================================================
%  8. NATURAL BOUNDARY VECTOR F
%  Only the outer edges (bid=2,3) carry the analytical Kirsch traction
%  t_bar = sigma_exact(x,y) . n. The hole (bid=5) is traction-free and is
%  simply never assembled. The reference resultant is computed
%  independently by integrating the exact traction directly over the
%  whole-domain outer edges (not the discretised mesh).
% ========================================================================
Fx = zeros(nnode,1);
Fy = zeros(nnode,1);
applied_resultant = zeros(2,1);
natural_count = 0;

for i = 1:nnode
    subs = gcells{i};

    for ss = 1:numel(subs)
        ip = subs(ss).patch;
        cb = subs(ss).bounds;
        p = patches(ip);

        for side = 1:4
            if ~subs(ss).active(side)
                continue
            end

            bid = Boundary_ID(ip,side,cb);
            if ~any(bid==[2,3])
                continue
            end

            for ig = 1:ng
                [a,b,Jsn] = Side_Map(cb,side,gp(ig));
                [x,y,xa,xb,ya,yb] = NURBS_Surface(a,b,p);
                [nx,ny] = BoundaryNormal(side,xa,xb,ya,yb);

                [~,~,S] = Exact_Kirsch(x,y,E,nu,a0,Tx);
                sxx = S(1); syy = S(2); txy = S(3);
                tr = [sxx*nx+txy*ny; txy*nx+syy*ny];

                dF = t*tr*SideMetric(side,xa,xb,ya,yb)*gw(ig)*Jsn;

                applied_resultant = applied_resultant+dF;
                Fx(i) = Fx(i)-dF(1);
                Fy(i) = Fy(i)-dF(2);
                natural_count = natural_count+1;
            end
        end
    end
end

F = [Fx;Fy];
assembly_time = toc(tic_assembly);

% Independent exact reference resultant, integrated over the whole-domain
% outer edges of both patches (not the discretised mesh).
[g16,w16] = NDM_Gauss(16);
expected_resultant = zeros(2,1);
outer_pairs = [1,2; 2,2];
cb_full = [0,1,0,1];

for q = 1:size(outer_pairs,1)
    ip = outer_pairs(q,1);
    side = outer_pairs(q,2);
    p = patches(ip);

    for ig = 1:numel(g16)
        [a,b,Jsn] = Side_Map(cb_full,side,g16(ig));
        [x,y,xa,xb,ya,yb] = NURBS_Surface(a,b,p);
        [nx,ny] = BoundaryNormal(side,xa,xb,ya,yb);

        [~,~,S] = Exact_Kirsch(x,y,E,nu,a0,Tx);
        sxx = S(1); syy = S(2); txy = S(3);
        tr = [sxx*nx+txy*ny; txy*nx+syy*ny];

        expected_resultant = expected_resultant + ...
            t*tr*SideMetric(side,xa,xb,ya,yb)*w16(ig)*Jsn;
    end
end

resultant_rel_error = norm(applied_resultant-expected_resultant) / ...
                       max(norm(expected_resultant),eps);


%% ========================================================================
%  9. ESSENTIAL BOUNDARY CONDITIONS (SYMMETRY)
%  Bottom edge (physical y=0): v = 0.  Left edge (physical x=0): u = 0.
%  Symmetry conditions imposed through single-component MLS row
%  replacement.
% ========================================================================
Kbc = K;
Fbc = F;

bottom_nodes = find(abs(node_xy(:,2)) < 1e-10*L);
left_nodes   = find(abs(node_xy(:,1)) < 1e-10*L);

for i = bottom_nodes(:)'
    ip = node_pid(i);
    [Nj,~,~,~,~,rcondA] = MLS_Global(node_ab(i,1),node_ab(i,2),ip,mls,patches(ip));
    min_rcondA = min(min_rcondA,rcondA);

    rowV = nnode+i;
    Kbc(rowV,:) = 0;
    Kbc(rowV,nnode+1:end) = Nj;
    Fbc(rowV) = 0;
end

for i = left_nodes(:)'
    ip = node_pid(i);
    [Nj,~,~,~,~,rcondA] = MLS_Global(node_ab(i,1),node_ab(i,2),ip,mls,patches(ip));
    min_rcondA = min(min_rcondA,rcondA);

    rowU = i;
    Kbc(rowU,:) = 0;
    Kbc(rowU,1:nnode) = Nj;
    Fbc(rowU) = 0;
end

%% ========================================================================
%  10. ROW SCALING AND LINEAR SOLUTION
% ========================================================================
row_scale = max(abs(Kbc),[],2);
if any(row_scale==0)
    error('Zero row detected in Kbc before solution.');
end

Ksolve = Kbc./row_scale;
Fsolve = Fbc./row_scale;

rcondKsolve = rcond(Ksolve);
sv = svd(Ksolve);
smax = max(sv);
rank_tol12 = nnz(sv > 1e-12*smax);
rank_tol14 = nnz(sv > 1e-14*smax);

tic_solve = tic;
Uglobal = Ksolve\Fsolve;
solve_time = toc(tic_solve);

Ucoef = Uglobal(1:nnode);
Vcoef = Uglobal(nnode+1:end);

algebraic_residual = norm(Ksolve*Uglobal-Fsolve)/max(norm(Fsolve),eps);

%% ========================================================================
%  11. FIELD-NODE RECOVERY AND BENCHMARK ERRORS
%  (Post-solve: recovery/plotting utilities are kept as local functions.)
% ========================================================================
[U,V,stress_node,min_rcondA] = ...
    Recover_Nodes(node_ab,node_pid,patches,mls,Cm,Ucoef,Vcoef,min_rcondA);

rel_L2_u = norm(U-u_node_exact)/max(norm(u_node_exact),eps);
rel_L2_v = norm(V-v_node_exact)/max(norm(v_node_exact),eps);
rel_L2_stress = norm(stress_node(:)-stress_exact(:))/max(norm(stress_exact(:)),eps);

max_abs_u = max(abs(U-u_node_exact));
max_abs_v = max(abs(V-v_node_exact));

polar_node = To_Polar(stress_node,node_xy);
rel_L2_polar_stress = norm(polar_node(:)-polar_exact(:))/max(norm(polar_exact(:)),eps);

hole_nodes = find(abs(hypot(node_xy(:,1),node_xy(:,2))-a0) < 1e-8);
max_hoop_numerical = max(polar_node(hole_nodes,2));
exact_kirsch_peak = 3*Tx;

%% ============ ADD ON CODING for u_exact and v_exact at teta=0 =============
%% Pointwise displacement benchmarks

% Point A: hole boundary, theta = 0 deg -> (a0,0)
% Used for u-displacement comparison
[~,id_A] = min((node_xy(:,1)-a0).^2 + node_xy(:,2).^2);

u_num_A   = U(id_A);
u_exact_A = u_node_exact(id_A);
v_num_A = V(id_A);
v_exact_A = v_node_exact(id_A);

% Point B: hole boundary, theta = 90 deg -> (0,a0)
% Used for v-displacement comparison
[~,id_B] = min(node_xy(:,1).^2 + (node_xy(:,2)-a0).^2);

u_num_B   = U(id_B);
v_num_B   = V(id_B);
u_exact_B = u_node_exact(id_B);
v_exact_B = v_node_exact(id_B);

% Composite-cell bookkeeping for the results summary.
nsub = cellfun(@numel,gcells);
n_active_segments = 0;
n_removed_segments = 0;

for i = 1:nnode
    subs = gcells{i};
    for k = 1:numel(subs)
        n_active_segments  = n_active_segments  + nnz(subs(k).active);
        n_removed_segments = n_removed_segments + nnz(~subs(k).active);
    end
end

raw_cell_count = sum(arrayfun(@(p) size(p.cell_bounds,1),patches));

%% ========================================================================
%  12. RESULTS SUMMARY
% ========================================================================
fprintf('\n========================================================================\n');
fprintf(' NDM-MLS PLANE-STRESS: %s\n',report_title);
fprintf('========================================================================\n');
fprintf('Geometry representation           : exact regular 2-patch NURBS\n');
fprintf('Hole radius a / outer L           : %.6f / %.6f\n',a0,L);
fprintf('Far-field traction Tx [Pa]        : %.6f\n',Tx);
fprintf('Patch-local nodes / cells         : %d / %d\n',size(all_xy,1),raw_cell_count);
fprintf('Unique global nodes / DOFs        : %d / %d\n',nnode,2*nnode);
fprintf('Global/composite cells            : %d\n',numel(gcells));
fprintf('  1-subcell / 2-subcell           : %d / %d\n',nnz(nsub==1),nnz(nsub==2));
fprintf('Active / removed side segments    : %d / %d\n',n_active_segments,n_removed_segments);
fprintf('Gauss points per active side      : %d\n',ng);
fprintf('MLS coordinate space              : global parametric chart chi in R^2\n');
fprintf('MLS chart                         : P1=(a,b), P2=(a,1+b)\n');
fprintf('MLS support / weight              : global chart / Gaussian\n');
fprintf('MLS completeness basis            : normalized physical cubic pulled through NURBS\n');
fprintf('MLS polynomial degree / scale     : %d / %.3f\n',mls.degree,mls.scale);
fprintf('Minimum MLS rcond(A)              : %.3e\n',min_rcondA);
fprintf('Maximum partition error           : %.3e\n',sf_max_partition_error);
fprintf('Maximum physical x/y repr. error  : %.3e m\n',sf_max_xy_reproduction_error);
fprintf('Maximum physical derivative err   : %.3e\n',sf_max_xy_derivative_error);
fprintf('Maximum interface chart mismatch  : %.3e\n',sf_max_interface_chart_mismatch);
fprintf('Maximum interface SF jump         : %.3e\n',sf_max_interface_sf_jump);
fprintf('Maximum interface gradient jump   : %.3e\n',sf_max_interface_grad_jump);
fprintf('Minimum K-side NURBS det(J)       : %.3e\n',min_K_detJ);
fprintf('K-side / natural Gauss evals      : %d / %d\n',k_count,natural_count);
fprintf('rcond(Ksolve)                     : %.3e\n',rcondKsolve);
fprintf('Rank at 1e-12 / 1e-14            : %d / %d of %d\n', ...
        rank_tol12,rank_tol14,2*nnode);
fprintf('Relative algebraic residual       : %.3e\n',algebraic_residual);

Print_Block('FORMULATION IDENTITY / IMPLEMENTATION LABELS');
fprintf('  Geometry                        : exact two-patch NURBS\n');
fprintf('  MLS support coordinates         : global parametric chart chi\n');
fprintf('  MLS weight metric               : Euclidean distance in chi\n');
fprintf('  MLS completeness                : geometry-pulled physical cubic\n');
fprintf('  NDM control cells               : patch-parametric composite cells\n');
fprintf('  Equilibrium integration         : active cell-side Gauss integration\n');
fprintf('  Core NDM kernel                 : C -> D -> A/B -> signed K rows\n');

Print_Block('A. EXACT-GEOMETRY VERIFICATION');
fprintf('  Exact / NURBS area              : %.12e / %.12e m^2\n',area_exact,area_nurbs);
fprintf('  Relative area error             : %.3e\n',area_rel_error);
fprintf('  Maximum hole-radius error       : %.3e m\n',err_hole);
fprintf('  Maximum interface mismatch      : %.3e m\n',interface_geom_mismatch);
fprintf('  Minimum geometry det(J)         : %.3e\n',min_geom_detJ);

Print_Block('B. BOUNDARY-LOAD VERIFICATION');
fprintf('  Applied resultant Fx/Fy         : %.6e / %.6e\n',applied_resultant(1),applied_resultant(2));
fprintf('  Reference resultant Fx/Fy       : %.6e / %.6e\n',expected_resultant(1),expected_resultant(2));
fprintf('  Relative resultant error        : %.3e\n',resultant_rel_error);

Print_Block('C. BENCHMARK ERROR MEASURES');
fprintf('  Relative L2 error in u          : %.3e\n',rel_L2_u);
fprintf('  Relative L2 error in v          : %.3e\n',rel_L2_v);
fprintf('  Maximum |u-u_exact|             : %.3e m\n',max_abs_u);
fprintf('  Maximum |v-v_exact|             : %.3e m\n',max_abs_v);
fprintf('  Relative L2 Cartesian stress    : %.3e\n',rel_L2_stress);
fprintf('  Relative L2 polar stress        : %.3e\n',rel_L2_polar_stress);

% ---- Kirsch stress concentration benchmark ----------------------------
peak_error_percent = abs(max_hoop_numerical-exact_kirsch_peak) ...
                     /abs(exact_kirsch_peak)*100;

Kt_numerical = max_hoop_numerical/Tx;
Kt_exact = 3.0;

fprintf('\n  KIRSCH STRESS CONCENTRATION\n');
fprintf('  Max hoop stress - Numerical     : %.6e Pa\n',max_hoop_numerical);
fprintf('  Max hoop stress - Analytical    : %.6e Pa\n',exact_kirsch_peak);
fprintf('  Peak hoop stress error          : %.6f %%\n',peak_error_percent);
fprintf('  Kt - Numerical                  : %.6f\n',Kt_numerical);
fprintf('  Kt - Analytical                : %.6f\n',Kt_exact);

fprintf('\n  POINTWISE DISPLACEMENT BENCHMARK\n');
fprintf('  At hole theta = 0 deg (x=a0, y=0)\n');
fprintf('  u numerical                     : %.6e m\n',u_num_A);
fprintf('  u analytical                    : %.6e m\n',u_exact_A);
fprintf('  v numerical                     : %.6e m\n',v_num_A);
fprintf('  v analytical                    : %.6e m\n',v_exact_A);


fprintf('\n  At hole theta = 90 deg (x=0, y=a0)\n');
fprintf('  u numerical                     : %.6e m\n',u_num_B);
fprintf('  u analytical                    : %.6e m\n',u_exact_B);
fprintf('  v numerical                     : %.6e m\n',v_num_B);
fprintf('  v analytical                    : %.6e m\n',v_exact_B);


Print_Block('D. COMPUTATION TIME');

fprintf('  Assembly time                   : %.6f s\n',assembly_time);
fprintf('  Solve time                      : %.6f s\n',solve_time);

%% ========================================================================
%  13. VISUALISATION
% ========================================================================
%  Standardised full graphical output (post-solve, kept as local
%  functions): displacement/stress contours, deformed grid, composite
%  integration background, boundary/loading schematic, and the Kirsch
%  hoop-stress profile on the hole boundary.
if show_plots
    data = Recover_Plot(patches,mls,Cm,Ucoef,Vcoef,121);

%% Maximum and minimum contour values

fprintf('\n MAXIMUM AND MINIMUM CONTOUR VALUES\n');

% Combine results from both patches
u_all   = [data(1).U(:);   data(2).U(:)];
v_all   = [data(1).V(:);   data(2).V(:)];

sxx_all = [data(1).Sxx(:); data(2).Sxx(:)];
syy_all = [data(1).Syy(:); data(2).Syy(:)];
txy_all = [data(1).Txy(:); data(2).Txy(:)];

% Displacement
fprintf('  Maximum u [m]       : %.8e\n',max(u_all));
fprintf('  Minimum u [m]       : %.8e\n',min(u_all));

fprintf('  Maximum v [m]       : %.8e\n',max(v_all));
fprintf('  Minimum v [m]       : %.8e\n',min(v_all));

% Stress XX
fprintf('  Maximum Sxx [Pa]    : %.6f\n',max(sxx_all));
fprintf('  Minimum Sxx [Pa]    : %.6f\n',min(sxx_all));

% Stress YY
fprintf('  Maximum Syy [Pa]    : %.6f\n',max(syy_all));
fprintf('  Minimum Syy [Pa]    : %.6f\n',min(syy_all));

% Shear stress XY
fprintf('  Maximum Txy [Pa]    : %.6f\n',max(txy_all));
fprintf('  Minimum Txy [Pa]    : %.6f\n',min(txy_all));



    Plot_Fields(data,patches,'kirsch');
    Plot_Deformed(data,patches,node_xy,U,V,L);
    Plot_Integration(patches,gcells,node_xy,gp);
    Plot_BC(patches,'kirsch',L,a0);
    Plot_Kirsch_Profile(patches,mls,Cm,Ucoef,Vcoef,E,nu,a0,Tx);
end

%% ========================================================================
%  RETURN STRUCTURE (for convergence / verification drivers)
% ========================================================================
R = struct( ...
    'eu',rel_L2_u,'ev',rel_L2_v,'es',rel_L2_stress, ...
    'resultant_error',resultant_rel_error,'rcondK',rcondKsolve, ...
    'residual',algebraic_residual, ...
    'interface_grad_jump',sf_max_interface_grad_jump, ...
    'min_rcondA',min_rcondA); %#ok<NASGU>


%% ========================================================================
%  LOCAL FUNCTIONS
%  Only low-level math primitives (used throughout Sections 2-13) and
%  post-solve recovery/plotting utilities are kept as functions here.
% ========================================================================

function [ux,uy,S,Sp] = Exact_Kirsch(x,y,E,nu,a0,Tx)
% Classical Kirsch plane-stress solution for a uniformly-tensioned
% infinite plate with a circular hole.
x = x(:); y = y(:);
r = hypot(x,y);
th = atan2(y,x);
A = a0^2./r.^2;
B = a0^4./r.^4;
c2 = cos(2*th);
s2 = sin(2*th);

sr = Tx/2.*(1-A)+Tx/2.*(1-4*A+3*B).*c2;
st = Tx/2.*(1+A)-Tx/2.*(1+3*B).*c2;
srt = -Tx/2.*(1+2*A-3*B).*s2;

ur = Tx/(2*E).*((1-nu).*r+(1+nu)*a0^2./r + ...
     ((1+nu).*r+4*a0^2./r-(1+nu)*a0^4./r.^3).*c2);
ut = -Tx/(2*E).*((1+nu).*r+2*(1-nu)*a0^2./r+(1+nu)*a0^4./r.^3).*s2;

c = cos(th); s = sin(th);
ux = ur.*c-ut.*s;
uy = ur.*s+ut.*c;

sxx = sr.*c.^2+st.*s.^2-2*srt.*s.*c;
syy = sr.*s.^2+st.*c.^2+2*srt.*s.*c;
txy = (sr-st).*s.*c+srt.*(c.^2-s.^2);

S = [sxx,syy,txy];
Sp = [sr,st,srt];
end

function P = To_Polar(S,xy)
% Transform [sigma_xx,sigma_yy,tau_xy] to [sigma_rr,sigma_tt,tau_rt].
n = size(S,1);
P = zeros(n,3);

for k = 1:n
    x = xy(k,1); y = xy(k,2);
    r = hypot(x,y);
    c = x/r; s = y/r;

    sxx = S(k,1); syy = S(k,2); txy = S(k,3);
    P(k,:) = [c^2*sxx+s^2*syy+2*c*s*txy, ...
              s^2*sxx+c^2*syy-2*c*s*txy, ...
              c*s*(syy-sxx)+(c^2-s^2)*txy];
end
end

function chi = Global_Chart(ip,a,b)
% Topology-consistent global chart: P1 uses chi=(a,b) directly, P2 shifts
% b by +1 so the shared interface lands on identical chart coordinates.
a = a(:); b = b(:);

if ip == 1
    chi = [a,b];
elseif ip == 2
    chi = [a,1+b];
else
    error('Global_Chart: invalid patch id.');
end
end

function p = Phys_Basis(x,y,L)
X = x/L; Y = y/L;
p = [1;X;Y;X^2;X*Y;Y^2;X^3;X^2*Y;X*Y^2;Y^3];
end

function dp = Phys_Basis_Deriv(x,y,dx,dy,L)
X = x/L; Y = y/L;
dX = dx/L; dY = dy/L;
dp = [0;dX;dY;2*X*dX;dX*Y+X*dY;2*Y*dY;3*X^2*dX; ...
      2*X*dX*Y+X^2*dY;dX*Y^2+2*X*Y*dY;3*Y^2*dY];
end

function P = Node_Phys_Matrix(mls)
X = mls.node_xy(:,1)/mls.Lref;
Y = mls.node_xy(:,2)/mls.Lref;
P = [ones(size(X)),X,Y,X.^2,X.*Y,Y.^2,X.^3,X.^2.*Y,X.*Y.^2,Y.^3];
end

function [Nj,rcondA] = MLS_Value(chi,x,y,mls)
d = chi(:)'-mls.node_chi;
s2 = mls.scale^2;
w = exp(-sum(d.^2,2)/s2);

P = Node_Phys_Matrix(mls);
p = Phys_Basis(x,y,mls.Lref);

A = P'*(w.*P);
B = P'.*w';

rcondA = rcond(A);
if rcondA < 1e-13
    error('MLS_Value: moment matrix nearly singular, rcond = %.3e.',rcondA);
end

Nj = p'*(A\B);
end

function [Nj,dNda,dNdb,Nx,Ny,rcondA] = MLS_Global(a,b,ip,mls,p)
chi = Global_Chart(ip,a,b);
chi = chi(1,:);

d = chi-mls.node_chi;
s2 = mls.scale^2;
w = exp(-sum(d.^2,2)/s2);
wa = -2*d(:,1)/s2.*w;
wb = -2*d(:,2)/s2.*w;

[x,y,xa,xb,ya,yb] = NURBS_Surface(a,b,p);

P  = Node_Phys_Matrix(mls);
pv = Phys_Basis(x,y,mls.Lref);
pa = Phys_Basis_Deriv(x,y,xa,ya,mls.Lref);
pb = Phys_Basis_Deriv(x,y,xb,yb,mls.Lref);

A = P'*(w.*P);
B = P'.*w';
Aa = P'*(wa.*P);
Ab = P'*(wb.*P);
Ba = P'.*wa';
Bb = P'.*wb';

rcondA = rcond(A);
if rcondA < 1e-13
    error('MLS_Global: moment matrix nearly singular, rcond = %.3e.',rcondA);
end

Z  = A\B;
Za = A\(Ba-Aa*Z);
Zb = A\(Bb-Ab*Z);

Nj   = pv'*Z;
dNda = pa'*Z+pv'*Za;
dNdb = pb'*Z+pv'*Zb;

G = [xa,ya;xb,yb]\[dNda;dNdb];
Nx = G(1,:);
Ny = G(2,:);
end

function bid = Boundary_ID(ip,side,cb)
% 1=bottom (symmetry v=0), 2=P1 outer edge, 3=P2 outer edge,
% 4=P2 top/y-axis (symmetry u=0), 5=hole (traction-free). 0=interior.
tol = 1e-12;
bid = 0;

if ip==1 && side==1 && abs(cb(3)) < tol
    bid = 1;
elseif ip==1 && side==2 && abs(cb(2)-1) < tol
    bid = 2;
elseif ip==2 && side==2 && abs(cb(2)-1) < tol
    bid = 3;
elseif ip==2 && side==3 && abs(cb(4)-1) < tol
    bid = 4;
elseif side==4 && abs(cb(1)) < tol
    bid = 5;
end
end

function [a,b,Jsn] = Side_Map(cb,side,xi)
a1 = cb(1); a2 = cb(2);
b1 = cb(3); b2 = cb(4);

switch side
    case 1
        a = 0.5*((a2-a1)*xi+a2+a1);
        b = b1;
        Jsn = 0.5*(a2-a1);
    case 2
        a = a2;
        b = 0.5*((b2-b1)*xi+b2+b1);
        Jsn = 0.5*(b2-b1);
    case 3
        a = 0.5*((a2-a1)*xi+a2+a1);
        b = b2;
        Jsn = 0.5*(a2-a1);
    case 4
        a = a1;
        b = 0.5*((b2-b1)*xi+b2+b1);
        Jsn = 0.5*(b2-b1);
    otherwise
        error('Side_Map: side must be 1, 2, 3 or 4.');
end
end

function [nx,ny] = BoundaryNormal(side,xa,xb,ya,yb)
switch side
    case 1
        q = [ya;-xa];
    case 2
        q = [yb;-xb];
    case 3
        q = [-ya;xa];
    case 4
        q = [-yb;xb];
    otherwise
        error('BoundaryNormal: side must be 1, 2, 3 or 4.');
end

q = q/norm(q);
nx = q(1);
ny = q(2);
end

function d = SideMetric(side,xa,xb,ya,yb)
if side == 1 || side == 3
    d = hypot(xa,ya);
else
    d = hypot(xb,yb);
end
end

function [U,V,stress_node,min_rcondA] = Recover_Nodes( ...
    node_ab,node_pid,patches,mls,Cm,Ucoef,Vcoef,min_rcondA)
nnode = size(node_ab,1);
U = zeros(nnode,1);
V = zeros(nnode,1);
stress_node = zeros(nnode,3);

for i = 1:nnode
    ip = node_pid(i);
    [Nj,~,~,Nx,Ny,rcondA] = MLS_Global(node_ab(i,1),node_ab(i,2),ip,mls,patches(ip));
    min_rcondA = min(min_rcondA,rcondA);

    U(i) = Nj*Ucoef;
    V(i) = Nj*Vcoef;

    strain = [Nx*Ucoef;Ny*Vcoef;Ny*Ucoef+Nx*Vcoef];
    stress_node(i,:) = (Cm*strain)';
end
end

function data = Recover_Plot(patches,mls,Cm,Ucoef,Vcoef,np)
data = repmat(struct('X',[],'Y',[],'U',[],'V',[],'Sxx',[],'Syy',[],'Txy',[]),1,2);

for ip = 1:2
    a_values = linspace(0,1,np);
    b_values = a_values;

    X = zeros(np); Y = X; U = X; V = X;
    Sxx = X; Syy = X; Txy = X;

    for j = 1:np
        for i = 1:np
            a = a_values(i);
            b = b_values(j);

            [x,y] = NURBS_Surface(a,b,patches(ip));
            [Nj,~,~,Nx,Ny] = MLS_Global(a,b,ip,mls,patches(ip));
            sigma = Cm*[Nx*Ucoef;Ny*Vcoef;Ny*Ucoef+Nx*Vcoef];

            X(j,i) = x;
            Y(j,i) = y;
            U(j,i) = Nj*Ucoef;
            V(j,i) = Nj*Vcoef;
            Sxx(j,i) = sigma(1);
            Syy(j,i) = sigma(2);
            Txy(j,i) = sigma(3);
        end
    end

    data(ip) = struct('X',X,'Y',Y,'U',U,'V',V,'Sxx',Sxx,'Syy',Syy,'Txy',Txy);
end
end

function Plot_Fields(data,patches,kind)

% Common font size
axis_fontsize = 18;

% Displacement colorbar range [m]
disp_clim = [ 0.00,     0.015;     % Displacement u
            -0.005,  0];   % Displacement v

% Displacement colorbar ticks
disp_ticks = {0.00:0.005:0.015, ...
             -0.005:0.001:0};

% Stress colorbar range [Pa]
stress_clim = [-1000, 3100;     % Stress XX
               -1200, 1200;     % Stress YY
               -1000, 1000];    % Shear stress XY

% Stress colorbar ticks
stress_ticks = {-1000:1000:3100, ...
                -1200:600:1200, ...
                -1000:500:1000};


figure('Color','w');
keys = {'U','V'};
titles = {'Displacement, u [m]','Displacement, v [m]'};

for k = 1:2
    subplot(1,2,k); hold on
    lev = Levels(data,keys{k},121);
    for ip = 1:2
        contourf(data(ip).X,data(ip).Y,data(ip).(keys{k}),lev,'LineStyle','none');
    end
    colormap(gca,jet(256));
    DrawBoundary(patches); %DrawInterface(patches);
    axis equal tight; 
    
    % Axis settings
    set(gca,'FontSize',axis_fontsize);
    xticks(0:0.2:1);   yticks(0:0.2:1);
    
    xlabel('x [m]','FontSize',axis_fontsize);
    ylabel('y [m]','FontSize',axis_fontsize);
    title(titles{k},'FontSize',axis_fontsize);

    % Colorbar settings
    clim(disp_clim(k,:));

    cb = colorbar;
    cb.FontSize = axis_fontsize;
    cb.Ticks = disp_ticks{k};
    
end
sgtitle('2-patch plate with circular hole - displacement contours');

figure('Color','w');
keys = {'Sxx','Syy','Txy'};
titles = {'\sigma_{xx} [Pa]','\sigma_{yy} [Pa]','\tau_{xy} [Pa]'};

for k = 1:3
    subplot(1,3,k); hold on
    lev = Levels(data,keys{k},121);

    for ip = 1:2
        contourf(data(ip).X,data(ip).Y,data(ip).(keys{k}),lev,'LineStyle','none');
    end
    colormap(gca,jet(256));
    DrawBoundary(patches); %DrawInterface(patches);
    axis equal tight; 
    
     % Axis settings
    set(gca,'FontSize',axis_fontsize);
    xticks(0:0.2:1);
    yticks(0:0.2:1);

    xlabel('x [m]','FontSize',axis_fontsize);
    ylabel('y [m]','FontSize',axis_fontsize);
    title(titles{k},'FontSize',axis_fontsize);

    % Colorbar settings
    clim(stress_clim(k,:));

    cb = colorbar;
    cb.FontSize = axis_fontsize;
    cb.Ticks = stress_ticks{k};

end
sgtitle(['2-patch plate with circular hole - ',kind,' stress contours']);
end

function lev = Levels(data,key,n)
v = [];
for ip = 1:numel(data)
    tmp = data(ip).(key);
    v = [v;tmp(:)]; %#ok<AGROW>
end

lo = min(v);
hi = max(v);
if abs(hi-lo) < 1e-14*max(1,abs(hi))
    lo = lo-1;
    hi = hi+1;
end

lev = linspace(lo,hi,n);
end

function Plot_Deformed(data,patches,node_xy,U,V,L)
sc = 0.12*L/max(max(hypot(U,V)),eps);

figure('Color','w'); hold on
for ip = 1:2
    d = data(ip);

    idx = round(linspace(1,size(d.X,1),7));
    for j = idx
        plot(d.X(j,:),d.Y(j,:),'--','Color',[0.65 0.65 0.65],'LineWidth',0.7);
        plot(d.X(j,:)+sc*d.U(j,:),d.Y(j,:)+sc*d.V(j,:),'-','Color',[0.85 0 0],'LineWidth',1.15);
    end

    idx = round(linspace(1,size(d.X,2),7));
    for i = idx
        plot(d.X(:,i),d.Y(:,i),'--','Color',[0.65 0.65 0.65],'LineWidth',0.7);
        plot(d.X(:,i)+sc*d.U(:,i),d.Y(:,i)+sc*d.V(:,i),'-','Color',[0.85 0 0],'LineWidth',1.15);
    end
end

plot(node_xy(:,1),node_xy(:,2),'.k','MarkerSize',6);
DrawBoundary(patches); DrawInterface(patches);
axis equal tight; xlabel('x [m]'); ylabel('y [m]');
title(sprintf('Undeformed / deformed MLS grid (scale=%.3g)',sc));
end

function Plot_Integration(patches,gcells,node_xy,gp)
figure('Color','w'); hold on

for i = 1:numel(gcells)
    subs = gcells{i};

    for ss = 1:numel(subs)
        p = patches(subs(ss).patch);
        cb = subs(ss).bounds;

        for side = 1:4
            if ~subs(ss).active(side)
                continue
            end

            tv = linspace(-1,1,20);
            pts = zeros(numel(tv),2);

            for k = 1:numel(tv)
                [a,b] = Side_Map(cb,side,tv(k));
                [pts(k,1),pts(k,2)] = NURBS_Surface(a,b,p);
            end

            plot(pts(:,1),pts(:,2),'Color',[0.55 0.55 0.55],'LineWidth',0.7);

            for ig = 1:numel(gp)
                [a,b] = Side_Map(cb,side,gp(ig));
                [x,y] = NURBS_Surface(a,b,p);
                plot(x,y,'.k','MarkerSize',3);
            end
        end
    end
end

% plot(node_xy(:,1),node_xy(:,2),'ko','MarkerFaceColor','b','MarkerSize',3);
% DrawBoundary(patches); DrawInterface(patches);
% axis equal tight; xlabel('x [m]'); ylabel('y [m]');
% title('NDM integration cells, Gauss points, nodes and patch interface');


%% ============================================================
% Plot NDM field nodes
% ============================================================
hNodes = plot(node_xy(:,1),node_xy(:,2),'bo', ...
    'MarkerFaceColor','b', ...
    'MarkerSize',5, ...
    'DisplayName','NDM-MLS Field Nodes');

hold on;

%% ============================================================
% Plot NURBS control points and control polygon
% ============================================================
for ip = 1:numel(patches)

    CP = patches(ip).Bcp;
    % 
    % NURBS control net: 2 radial x 3 circumferential
    CPgrid = reshape(CP,[2,3,2]);

    % % Connect control points along radial direction
    % for j = 1:3
    %     plot(squeeze(CPgrid(:,j,1)), ...
    %          squeeze(CPgrid(:,j,2)), ...
    %          'm--','LineWidth',0.8,...
    %          'HandleVisibility','off');
    % end
    % 
    % % Connect control points along circumferential direction
    % for i = 1:2
    %     plot(squeeze(CPgrid(i,:,1)), ...
    %          squeeze(CPgrid(i,:,2)), ...
    %          'm--','LineWidth',0.8, ...
    %          'HandleVisibility','off');
    % end

% ============================================================
% Connect NURBS control points along OUTER PERIMETER only
% ============================================================

% Inner curved boundary control polygon (hole)
plot(squeeze(CPgrid(1,:,1)), ...
     squeeze(CPgrid(1,:,2)), ...
     'r--','LineWidth',2, ...
     'HandleVisibility','off');

% Outer boundary control polygon
plot(squeeze(CPgrid(2,:,1)), ...
     squeeze(CPgrid(2,:,2)), ...
     'r--','LineWidth',2, ...
     'HandleVisibility','off');

% Bottom symmetry boundary (Patch 1 only)
if ip == 1
    plot(squeeze(CPgrid(:,1,1)), ...
         squeeze(CPgrid(:,1,2)), ...
         'r--','LineWidth',2, ...
         'HandleVisibility','off');
end

% Left symmetry boundary (Patch 2 only)
if ip == 2
    plot(squeeze(CPgrid(:,3,1)), ...
         squeeze(CPgrid(:,3,2)), ...
         'r--','LineWidth',2, ...
         'HandleVisibility','off');
end

    % Plot actual NURBS control points
    if ip == 1
        hCP = plot(CP(:,1),CP(:,2),'rs', ...
            'MarkerFaceColor','r', ...
            'MarkerSize',9, ...
            'DisplayName','NURBS Control Points');
    else
        plot(CP(:,1),CP(:,2),'rs', ...
            'MarkerFaceColor','r', ...
            'MarkerSize',9, ...
            'HandleVisibility','off');
    end

end

%% ============================================================
% Plot physical boundaries and patch interface
% ============================================================
DrawBoundary(patches);
DrawInterface(patches);

axis equal tight;
xlabel('x [m]');
ylabel('y [m]');

% title('NDM Integration Cells and NURBS Control Points');

legend([hNodes,hCP], ...
    {'NDM-MLS Field Nodes','NURBS Control Points'}, ...
    'Location','northwest');

hold off;



end



function Plot_BC(patches,kind,L,a0)
figure('Color','w'); hold on
DrawBoundary(patches); DrawInterface(patches);

if strcmpi(kind,'kirsch')
    plot([a0,L],[0,0],'r-','LineWidth',2.5,'DisplayName','v=0 symmetry');
    plot([0,0],[a0,L],'b-','LineWidth',2.5,'DisplayName','u=0 symmetry');
    title('Kirsch BC: symmetry, traction-free hole, exact outer traction');
else
    plot([a0,L],[0,0],'r-','LineWidth',2.5,'DisplayName','exact u,v Dirichlet');
    title('Patch test BC: bottom Dirichlet; exact traction elsewhere');
end

legend('Location','best');
axis equal tight; xlabel('x [m]'); ylabel('y [m]');
end

function Plot_Kirsch_Profile(patches,mls,Cm,Ucoef,Vcoef,E,nu,a0,Tx)
th = linspace(0,pi/2,181);
sn = zeros(size(th));
se = sn;

for k = 1:numel(th)
    q = th(k);
    if q <= pi/4
        ip = 1; b = q/(pi/4);
    else
        ip = 2; b = (q-pi/4)/(pi/4);
    end

    [~,~,~,Nx,Ny] = MLS_Global(0,b,ip,mls,patches(ip));
    [x,y] = NURBS_Surface(0,b,patches(ip));

    sigma = (Cm*[Nx*Ucoef;Ny*Vcoef;Ny*Ucoef+Nx*Vcoef])';
    pol = To_Polar(sigma,[x,y]);

    [~,~,~,pex] = Exact_Kirsch(x,y,E,nu,a0,Tx);

    sn(k) = pol(2);
    se(k) = pex(2);
end

figure('Color','w');
plot(th*180/pi,se,'k--','LineWidth',1.3); hold on
plot(th*180/pi,sn,'r-','LineWidth',1.2);
grid on; xlabel('\theta [deg]'); ylabel('\sigma_{\theta\theta} on hole');
title('Kirsch hoop-stress profile on hole boundary');
legend('Exact','NDM-MLS','Location','best');
end

function DrawBoundary(patches)
pairs = [1,1; 1,2; 2,2; 2,3; 1,4; 2,4];
for k = 1:size(pairs,1)
    PlotPatchSide(patches(pairs(k,1)),pairs(k,2),'k','-',1);
end
end

function DrawInterface(patches)
PlotPatchSide(patches(1),3,[0.25 0.25 0.25],'--',0.9);
end

function PlotPatchSide(p,side,color,line_style,line_width)
tv = linspace(-1,1,120);
pts = zeros(numel(tv),2);

for k = 1:numel(tv)
    [a,b] = Side_Map([0,1,0,1],side,tv(k));
    [pts(k,1),pts(k,2)] = NURBS_Surface(a,b,p);
end

plot(pts(:,1),pts(:,2),'Color',color,'LineStyle',line_style,'LineWidth',line_width);
end

function [x,y,xa,xb,ya,yb] = NURBS_Surface(a,b,p)
[Na,dNa] = BSpline_Basis1D(a,p.p,p.knot_a);
[Nb,dNb] = BSpline_Basis1D(b,p.q,p.knot_b);

N0 = [];
Nda = [];
Ndb = [];

for j = 1:numel(Nb)
    for i = 1:numel(Na)
        N0(end+1) = Na(i)*Nb(j); %#ok<AGROW>
        Nda(end+1) = dNa(i)*Nb(j); %#ok<AGROW>
        Ndb(end+1) = Na(i)*dNb(j); %#ok<AGROW>
    end
end

w = p.wcp(:)';
NW = N0.*w;
Wa = Nda.*w;
Wb = Ndb.*w;

W = sum(NW);
sumWa = sum(Wa);
sumWb = sum(Wb);

R = NW/W;
Ra = (Wa*W-NW*sumWa)/W^2;
Rb = (Wb*W-NW*sumWb)/W^2;

x = R*p.Bcp(:,1);
y = R*p.Bcp(:,2);

xa = Ra*p.Bcp(:,1);
xb = Rb*p.Bcp(:,1);
ya = Ra*p.Bcp(:,2);
yb = Rb*p.Bcp(:,2);
end

function [N,dN] = BSpline_Basis1D(u,p,U)
N = BasisDeg(u,p,U);

if p == 0
    dN = zeros(size(N));
    return
end

M = BasisDeg(u,p-1,U);
dN = zeros(size(N));
tol = 100*eps(max(1,max(abs(U))));

for i = 1:numel(N)
    d1 = U(i+p)-U(i);
    d2 = U(i+p+1)-U(i+1);

    if abs(d1) > tol
        dN(i) = dN(i)+p*M(i)/d1;
    end
    if abs(d2) > tol
        dN(i) = dN(i)-p*M(i+1)/d2;
    end
end
end

function N = BasisDeg(u,p,U)
m = numel(U);
tol = 100*eps(max(1,max(abs(U))));
M = zeros(1,m-1);

if abs(u-U(end)) <= tol
    id = find(diff(U)>tol,1,'last');
    M(id) = 1;
else
    for i = 1:m-1
        if U(i) <= u && u < U(i+1)
            M(i) = 1;
        end
    end
end

for k = 1:p
    C = zeros(1,m-k-1);

    for i = 1:numel(C)
        d1 = U(i+k)-U(i);
        d2 = U(i+k+1)-U(i+1);

        if abs(d1) > tol
            C(i) = C(i)+(u-U(i))/d1*M(i);
        end
        if abs(d2) > tol
            C(i) = C(i)+(U(i+k+1)-u)/d2*M(i+1);
        end
    end

    M = C;
end

N = M;
end

function [gp,gw] = NDM_Gauss(n)
if n == 1
    gp = 0;
    gw = 2;
    return
end

k = (1:n-1)';
beta = k./sqrt(4*k.^2-1);
Jg = diag(beta,1)+diag(beta,-1);

[V,Dg] = eig(Jg);
[gp,id] = sort(diag(Dg));
V = V(:,id);
gw = 2*(V(1,:)'.^2);
end

function Print_Block(title_text)
fprintf('\n------------------------------------------------------------------------\n');
fprintf(' %s\n',title_text);
fprintf('------------------------------------------------------------------------\n');
end