% ========================================================================
% File    : NDMMLS_PS_QuarterDisc_3Patch_RotatingDisk.m
% Project : NDM 2.0 - 2D Plane-Stress Standalone Benchmarks
% Case    : Quarter-Disc Three-Patch Multipatch Solid Rotating Disk
%
% Method  : NURBS-Divergence-Meshless (NDM) Method
% Geometry: Exact regular 3-patch NURBS quarter disc (central square patch
%           + two outer biquadratic-in-b patches, no collapsed edges)
% Field   : Moving Least Squares (MLS) approximation, cubic basis,
%           geometry-pulled formulation, in a single topology-consistent
%           global parametric chart (z,e) spanning all three patches
%
% Coordinates:
%   Natural space         : (xi,eta)
%   Patch-local parametric: (a,b)
%   Global chart           : (z,e)
%   Physical space          : (x,y)
%
% Naming convention:
%   NDMMLS_PS_<Geometry>_<Case>.m
%
% Revision        : Parametric-native MLS repeat benchmark (24/08/2026)
%                   All pre-solve steps (multipatch geometry, topology
%                   merge, MLS setup, verification audits, K and F
%                   assembly) are inlined in the main script, matching
%                   the rest of the NDM benchmark family. Only low-level
%                   math primitives (NURBS evaluation, global-chart MLS
%                   shape functions, side mapping) and post-solve
%                   recovery/reporting/plotting routines remain as local
%                   functions below MAIN.
%
% Formulation (regular 3-patch multipatch, rotating-disk variant):
%   - Unlike the single collapsed-patch rotating-disk benchmark, this
%     geometry avoids the degenerate centre entirely: a central square
%     patch (P1) plus two outer patches (P2, P3) tile the quarter disc
%     exactly, with NO collapsed control points and NO singular centre.
%     Stress is therefore recovered everywhere, with no exclusion.
%   - A single TOPOLOGY-CONSISTENT GLOBAL CHART (z,e) is built (bilinear
%     blend of per-patch corner chart coordinates) so MLS support/weight
%     can be measured consistently across patch boundaries.
%   - The MLS polynomial basis is GEOMETRY-PULLED (built from physical
%     nodal coordinates x_n,y_n); support/weight remain in the chart.
%   - The load here is a CENTRIFUGAL BODY FORCE (rho*omega^2*[x;y] per
%     unit volume), integrated over the full 2-D area of every patch-
%     local sub-cell - independent of the active-side mask, since body-
%     force integration is a domain integral.
%   - Essential boundary conditions are SYMMETRY conditions (v=0 on the
%     x-axis, u=0 on the y-axis). The outer rim is traction-free. Unlike
%     the patch tests, the x-axis and y-axis sides remain part of the K
%     assembly (their tangential-equation row only, not both rows), since
%     only one displacement component is constrained there.
%   - The NDM C-D-A-B-K construction remains explicit in MAIN, unchanged
%     from the other benchmarks in this family.
%
% Reference (Python v2, source script
% NDM_PS_QuarterDisc_3Patch_RotatingDisk_v2p0_standard.py):
%   relative L2 u       : 1.600e-11
%   relative L2 v       : 1.194e-11
%   relative L2 stress  : 9.899e-11
%   algebraic residual  : 3.042e-15
%   note                : geometry-pulled cubic
% ========================================================================

clc; clear; close all;
show_plots = true;

%% ========================================================================
%  1. MATERIAL, GEOMETRY AND ROTATION DATA
% ========================================================================
E  = 210e9;
nu = 0.30;
t  = 0.01;

Cm = (E/(1-nu^2))*[1,nu,0;
                   nu,1,0;
                   0,0,(1-nu)/2];

R0    = 1.0;                    % Quarter-disc radius [m]
c     = 0.5*R0;                 % Central-square half-width [m]
cbar  = c/R0;                   % Normalised half-width, used in the global chart
rho   = 7800;                   % Material density [kg/m^3]
omega = 100;                    % Angular velocity [rad/s]

report_title = '3-PATCH QUARTER-DISC SOLID ROTATING DISK';

%% ========================================================================
%  2. EXACT REGULAR THREE-PATCH NURBS GEOMETRY
%  P1: central square (biquadratic, rational corner weights cos(pi/8))
%  P2: lower outer wedge (linear radial x quadratic circumferential)
%  P3: upper outer wedge (linear radial x quadratic circumferential)
%
%  Patch-local side convention (each patch uses its own [0,1]x[0,1]):
%    S1: bottom (x-axis), S2: right/outer, S3: top, S4: left/inner
% ========================================================================
w_corner = cos(pi/8);
m_apex   = R0*tan(pi/8);
d_diag   = R0/sqrt(2);
wa       = [1,w_corner,1];

patches = struct('p',{},'q',{},'knot_a',{},'knot_b',{},'Bcp',{},'wcp',{}, ...
                  'node_ab',{},'node_xy',{},'cell_bounds',{});

% --- P1: central square, biquadratic ------------------------------------
xv = [0,c/2,c];
yv = xv;
Bcp1 = zeros(9,2);
wcp1 = zeros(9,1);
id = 0;
for jb = 1:3
    for ia = 1:3
        id = id+1;
        Bcp1(id,:) = [xv(ia),yv(jb)];
        wcp1(id) = wa(ia)*wa(jb);
    end
end
patches(1).p = 2; patches(1).q = 2;
patches(1).knot_a = [0 0 0 1 1 1];
patches(1).knot_b = [0 0 0 1 1 1];
patches(1).Bcp = Bcp1;
patches(1).wcp = wcp1;

% --- P2: lower outer wedge (linear a, quadratic b) -----------------------
inner2 = [c,0; c,c/2; c,c];
outer2 = [R0,0; R0,m_apex; d_diag,d_diag];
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

% --- P3: upper outer wedge (linear a, quadratic b) -----------------------
inner3 = [c,c; c/2,c; 0,c];
outer3 = [d_diag,d_diag; m_apex,R0; 0,R0];
Bcp3 = zeros(6,2);
wcp3 = zeros(6,1);
id = 0;
for jb = 1:3
    for ia = 1:2
        id = id+1;
        if ia == 1
            Bcp3(id,:) = inner3(jb,:);
        else
            Bcp3(id,:) = outer3(jb,:);
        end
        wcp3(id) = wa(jb);
    end
end
patches(3).p = 1; patches(3).q = 2;
patches(3).knot_a = [0 0 1 1];
patches(3).knot_b = [0 0 0 1 1 1];
patches(3).Bcp = Bcp3;
patches(3).wcp = wcp3;

[gp,gw] = NDM_Gauss(5);
ng = 5;                         % Gauss points per active cell side

%% ========================================================================
%  3. DISCRETISATION AND MULTI-PATCH TOPOLOGY MERGE
%  Raw parametric field nodes are generated on a uniform (a,b) grid within
%  each patch, mapped to the global chart (z,e), then merged by physical
%  coincidence across patch boundaries. Each unique physical node
%  accumulates one composite cell entry per contributing patch; the
%  shared interface sides are marked inactive on BOTH contributing
%  patches so they are never double-integrated in K or F.
% ========================================================================
mx = 6;
my = 6;

all_ab = [];
all_xy = [];
all_chart = [];
raw_pid = [];
raw_lid = [];

for ip = 1:numel(patches)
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

    zz = Global_Chart(ip,ab(:,1),ab(:,2),cbar);

    all_ab = [all_ab;ab]; %#ok<AGROW>
    all_xy = [all_xy;xy]; %#ok<AGROW>
    all_chart = [all_chart;zz]; %#ok<AGROW>
    raw_pid = [raw_pid;ip*ones(size(ab,1),1)]; %#ok<AGROW>
    raw_lid = [raw_lid;(1:size(ab,1))']; %#ok<AGROW>
end

merge_tol = 1e-10*R0;
key = round(all_xy/merge_tol)*merge_tol;
[~,ia,ic] = unique(key,'rows','stable');

node_xy = all_xy(ia,:);
node_ab = all_ab(ia,:);
node_pid = raw_pid(ia);
node_chart = all_chart(ia,:);
nnode = size(node_xy,1);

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

    % Deactivate the shared interface sides so they are integrated only
    % once (i.e. not at all, since they are interior to the merged mesh).
    if any(pids==1) && any(pids==2)
        i1 = find(pids==1,1); i2 = find(pids==2,1);
        subs(i1).active(2) = false;
        subs(i2).active(4) = false;
    end
    if any(pids==1) && any(pids==3)
        i1 = find(pids==1,1); i3 = find(pids==3,1);
        subs(i1).active(3) = false;
        subs(i3).active(4) = false;
    end
    if any(pids==2) && any(pids==3)
        i2 = find(pids==2,1); i3 = find(pids==3,1);
        subs(i2).active(3) = false;
        subs(i3).active(1) = false;
    end

    gcells{gid} = subs;
end

%% ========================================================================
%  4. MLS FIELD DEFINITION (GLOBAL CHART, GEOMETRY-PULLED CUBIC BASIS)
%  MLS support/weight is measured in the topology-consistent global chart
%  (z,e); the polynomial basis is geometry-pulled from physical (x,y).
% ========================================================================
mls.degree = 3;
mls.scale = 0.25;               % Stable full-rank baseline in unit chart domain
mls.node_chart = node_chart;
mls.node_xy = node_xy;

%% ========================================================================
%  5. EXACT ROTATING-DISK SOLUTION AT FIELD NODES
% ========================================================================
[u_node_exact,v_node_exact,stress_exact,polar_exact] = ...
    Exact_Rot(node_xy(:,1),node_xy(:,2),E,nu,rho,omega,R0);

%% ========================================================================
%  6. VERIFICATION PRE-CHECKS
%  MLS reproduction audit (partition of unity, physical coordinate/
%  derivative reproduction, interface chart/shape-function/gradient
%  continuity) and exact-geometry audit (integrated quarter-disc area,
%  rim-radius error, patch-interface geometric mismatch).
% ========================================================================

% --- MLS reproduction and interface-continuity audit ---------------------
sf_max_partition_error = 0;
sf_max_xy_reproduction_error = 0;
sf_max_xy_derivative_error = 0;
sf_max_interface_chart_mismatch = 0;
sf_max_interface_sf_jump = 0;
sf_max_interface_grad_jump = 0;
sf_min_rcondA = 1;

xn = node_xy(:,1);
yn = node_xy(:,2);

for ip = 1:3
    for b = linspace(0,1,13)
        for a = linspace(0,1,13)
            [Nj,~,~,Nx,Ny,rcondA] = MLS_Global(a,b,ip,mls,patches(ip),cbar);
            [x,y] = NURBS_Surface(a,b,patches(ip));

            sf_min_rcondA = min(sf_min_rcondA,rcondA);
            sf_max_partition_error = max(sf_max_partition_error,abs(sum(Nj)-1));
            sf_max_xy_reproduction_error = max([sf_max_xy_reproduction_error, ...
                abs(Nj*xn-x),abs(Nj*yn-y)]);
            sf_max_xy_derivative_error = max([sf_max_xy_derivative_error, ...
                abs(Nx*xn-1),abs(Nx*yn),abs(Ny*xn),abs(Ny*yn-1)]);
        end
    end
end

for ss = linspace(0,1,51)
    interface_probes = { ...
        [1,1,ss,2,0,ss], ...
        [1,ss,1,3,0,1-ss], ...
        [2,ss,1,3,ss,0]};

    for k = 1:3
        q = interface_probes{k};

        z1 = Global_Chart(q(1),q(2),q(3),cbar);
        z2 = Global_Chart(q(4),q(5),q(6),cbar);

        [x1,y1] = NURBS_Surface(q(2),q(3),patches(q(1)));
        [x2,y2] = NURBS_Surface(q(5),q(6),patches(q(4)));

        N1 = MLS_Value(z1(1),z1(2),x1,y1,mls);
        N2 = MLS_Value(z2(1),z2(2),x2,y2,mls);

        sf_max_interface_chart_mismatch = max(sf_max_interface_chart_mismatch,max(abs(z1-z2)));
        sf_max_interface_sf_jump = max(sf_max_interface_sf_jump,max(abs(N1-N2)));

        [~,~,~,Nx1,Ny1,~] = MLS_Global(q(2),q(3),q(1),mls,patches(q(1)),cbar);
        [~,~,~,Nx2,Ny2,~] = MLS_Global(q(5),q(6),q(4),mls,patches(q(4)),cbar);

        sf_max_interface_grad_jump = max([sf_max_interface_grad_jump, ...
            max(abs(Nx1-Nx2)),max(abs(Ny1-Ny2))]);
    end
end

% --- Exact-geometry audit -----------------------------------------------
[gp9,gw9] = NDM_Gauss(9);
area_nurbs = 0;
min_geom_detJ = inf;

for ip = 1:3
    p = patches(ip);
    for ic2 = 1:size(p.cell_bounds,1)
        cb = p.cell_bounds(ic2,:);
        Ja = 0.5*(cb(2)-cb(1));
        Jb = 0.5*(cb(4)-cb(3));

        for i = 1:numel(gp9)
            a = 0.5*((cb(2)-cb(1))*gp9(i)+cb(2)+cb(1));

            for j = 1:numel(gp9)
                b = 0.5*((cb(4)-cb(3))*gp9(j)+cb(4)+cb(3));

                [~,~,xa,xb,ya,yb] = NURBS_Surface(a,b,p);
                detJ = xa*yb-xb*ya;

                area_nurbs = area_nurbs+detJ*gw9(i)*gw9(j)*Ja*Jb;
                min_geom_detJ = min(min_geom_detJ,detJ);
            end
        end
    end
end

area_exact = pi*R0^2/4;
area_rel_error = abs(area_nurbs-area_exact)/area_exact;

err_rim = 0;
for ip = 2:3
    for b = linspace(0,1,301)
        [x,y] = NURBS_Surface(1,b,patches(ip));
        err_rim = max(err_rim,abs(hypot(x,y)-R0));
    end
end

interface_geom_mismatch = max([ ...
    InterfaceMismatch(patches(1),2,patches(2),4,false), ...
    InterfaceMismatch(patches(1),3,patches(3),4,true), ...
    InterfaceMismatch(patches(2),3,patches(3),1,false)]);

%% ========================================================================
%  7. NDM GLOBAL MATRIX K
%  Assembly loops over composite (merged) field nodes; each accumulates
%  contributions from its own set of patch-local sub-cells, using only
%  the active sides of each sub-cell. The outer rim is excluded entirely
%  (traction-free, Section 8 never assembles a load there). The x-axis
%  and y-axis sides ARE still assembled here, but with the row of the
%  constrained displacement component zeroed out of the side integral,
%  since only one component (v on x-axis, u on y-axis) is essential.
% ========================================================================
K = zeros(2*nnode,2*nnode);
min_rcondA = sf_min_rcondA;
min_detJ = inf;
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

            [on_outer,on_xaxis,on_yaxis] = ClassifyBoundary(ip,side,cb);
            if on_outer
                continue
            end

            for ig = 1:ng
                [a,b,Jsn] = Side_Map(cb,side,gp(ig));
                [~,~,xa,xb,ya,yb] = NURBS_Surface(a,b,p);

                detJ = xa*yb-xb*ya;
                if detJ <= 0
                    error('Non-positive NURBS Jacobian detected: detJ = %.3e',detJ);
                end

                [~,dNda,dNdb,~,~,rcondA] = MLS_Global(a,b,ip,mls,p,cbar);
                min_rcondA = min(min_rcondA,rcondA);
                min_detJ = min(min_detJ,detJ);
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
                if on_xaxis
                    Q(1,:) = 0;
                elseif on_yaxis
                    Q(2,:) = 0;
                end

                K(rows_i,:) = K(rows_i,:)+t*gw(ig)*Jsn*Q;
            end
        end
    end
end

%% ========================================================================
%  8. BODY-FORCE LOAD VECTOR F
%  Centrifugal body force rho*omega^2*[x;y] per unit volume, integrated
%  over the FULL 2-D area of every patch-local sub-cell of every
%  composite node. This is a domain (area) integral, independent of the
%  active-side mask used for the boundary line integrals in K.
% ========================================================================
Fx = zeros(nnode,1);
Fy = zeros(nnode,1);
applied_resultant = zeros(2,1);
body_force_gauss_count = 0;
min_body_detJ = inf;

for i = 1:nnode
    subs = gcells{i};

    for ss = 1:numel(subs)
        ip = subs(ss).patch;
        cb = subs(ss).bounds;
        p = patches(ip);
        Ja = 0.5*(cb(2)-cb(1));
        Jb = 0.5*(cb(4)-cb(3));

        for ia = 1:ng
            a = 0.5*((cb(2)-cb(1))*gp(ia)+cb(2)+cb(1));

            for ib = 1:ng
                b = 0.5*((cb(4)-cb(3))*gp(ib)+cb(4)+cb(3));

                [x,y,xa,xb,ya,yb] = NURBS_Surface(a,b,p);
                detJ = xa*yb-xb*ya;
                if detJ <= 0
                    error('Non-positive body-force det(J) detected.');
                end

                dA = detJ*gw(ia)*gw(ib)*Ja*Jb;
                dF = t*rho*omega^2*[x;y]*dA;

                applied_resultant = applied_resultant+dF;
                Fx(i) = Fx(i)-dF(1);
                Fy(i) = Fy(i)-dF(2);

                body_force_gauss_count = body_force_gauss_count+1;
                min_body_detJ = min(min_body_detJ,detJ);
            end
        end
    end
end

F = [Fx;Fy];

expected_resultant = t*rho*omega^2*R0^3/3*ones(2,1);
resultant_rel_error = norm(applied_resultant-expected_resultant) / ...
                       max(norm(expected_resultant),eps);

raw_cell_count = sum(arrayfun(@(p) size(p.cell_bounds,1),patches));
expected_body_gauss_count = raw_cell_count*ng*ng;

%% ========================================================================
%  9. ESSENTIAL BOUNDARY CONDITIONS (SYMMETRY)
%  x-axis nodes: v = 0.  y-axis nodes: u = 0.  Symmetry conditions
%  imposed through single-component MLS row replacement.
% ========================================================================
Kbc = K;
Fbc = F;

xaxis_nodes = find(abs(node_xy(:,2)) < 1e-10*R0);
yaxis_nodes = find(abs(node_xy(:,1)) < 1e-10*R0);

for i = xaxis_nodes(:)'
    ip = node_pid(i);
    [Nj,~,~,~,~,rcondA] = MLS_Global(node_ab(i,1),node_ab(i,2),ip,mls,patches(ip),cbar);
    min_rcondA = min(min_rcondA,rcondA);

    rowV = nnode+i;
    Kbc(rowV,:) = 0;
    Kbc(rowV,nnode+1:end) = Nj;
    Fbc(rowV) = 0;
end

for i = yaxis_nodes(:)'
    ip = node_pid(i);
    [Nj,~,~,~,~,rcondA] = MLS_Global(node_ab(i,1),node_ab(i,2),ip,mls,patches(ip),cbar);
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

Uglobal = Ksolve\Fsolve;
Ucoef = Uglobal(1:nnode);
Vcoef = Uglobal(nnode+1:end);

algebraic_residual = norm(Ksolve*Uglobal-Fsolve)/max(norm(Fsolve),eps);

%% ========================================================================
%  11. FIELD-NODE RECOVERY AND BENCHMARK ERRORS
%  No collapsed centre exists in this geometry, so stress is recovered
%  and included in the error norm at every node.
%  (Post-solve: recovery/plotting utilities are kept as local functions.)
% ========================================================================
[U,V,stress_node,min_rcondA] = ...
    Recover_Nodes(node_ab,node_pid,patches,mls,cbar,Cm,Ucoef,Vcoef,min_rcondA);

rel_L2_u = norm(U-u_node_exact)/max(norm(u_node_exact),eps);
rel_L2_v = norm(V-v_node_exact)/max(norm(v_node_exact),eps);
rel_L2_stress = norm(stress_node(:)-stress_exact(:))/max(norm(stress_exact(:)),eps);

max_abs_u = max(abs(U-u_node_exact));
max_abs_v = max(abs(V-v_node_exact));

stress_polar = To_Polar(stress_node,node_xy);
rel_L2_sigma_rr = norm(stress_polar(:,1)-polar_exact(:,1))/norm(polar_exact(:,1));
rel_L2_sigma_tt = norm(stress_polar(:,2)-polar_exact(:,2))/norm(polar_exact(:,2));
max_abs_tau_rt = max(abs(stress_polar(:,3)));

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

%% ========================================================================
%  12. RESULTS SUMMARY
% ========================================================================
fprintf('\n========================================================================\n');
fprintf(' NDM-MLS PLANE-STRESS: %s\n',report_title);
fprintf('========================================================================\n');
fprintf('Geometry representation           : exact regular 3-patch NURBS\n');
fprintf('Quarter-disc radius R [m]         : %.6f\n',R0);
fprintf('Central-square half-width c [m]   : %.6f\n',c);
fprintf('Mass density rho [kg/m^3]         : %.6f\n',rho);
fprintf('Angular velocity [rad/s]          : %.6f\n',omega);
fprintf('Angular velocity [rpm]            : %.6f\n',omega*60/(2*pi));
fprintf('Number of NURBS patches           : %d\n',numel(patches));
fprintf('Patch-local nodes                 : %d\n',size(all_xy,1));
fprintf('Unique global field nodes         : %d\n',nnode);
fprintf('Degrees of freedom                : %d\n',2*nnode);
fprintf('Patch-local integration cells     : %d\n',raw_cell_count);
fprintf('Global/composite NDM cells        : %d\n',numel(gcells));
fprintf('  1-subcell / 2-subcell / 3-sub   : %d / %d / %d\n', ...
        nnz(nsub==1),nnz(nsub==2),nnz(nsub==3));
fprintf('Active / removed side segments    : %d / %d\n',n_active_segments,n_removed_segments);
fprintf('Gauss points per active side      : %d\n',ng);
fprintf('MLS coordinate space              : topology-consistent global chart (z,e)\n');
fprintf('MLS correction/enrichment         : geometry-pulled physical cubic completeness\n');
fprintf('MLS polynomial degree / scale     : %d / %.3f\n',mls.degree,mls.scale);
fprintf('Minimum MLS rcond(A)              : %.3e\n',min_rcondA);
fprintf('Maximum partition error           : %.3e\n',sf_max_partition_error);
fprintf('Maximum physical reproduction err : %.3e m\n',sf_max_xy_reproduction_error);
fprintf('Maximum physical derivative err   : %.3e\n',sf_max_xy_derivative_error);
fprintf('Maximum interface chart mismatch  : %.3e\n',sf_max_interface_chart_mismatch);
fprintf('Maximum interface SF jump         : %.3e\n',sf_max_interface_sf_jump);
fprintf('Maximum interface gradient jump   : %.3e\n',sf_max_interface_grad_jump);
fprintf('Minimum K-side NURBS det(J)       : %.3e\n',min_detJ);
fprintf('K-side Gauss evaluations          : %d\n',k_count);
fprintf('Body-force Gauss evaluations      : %d / expected %d\n', ...
        body_force_gauss_count,expected_body_gauss_count);
fprintf('Minimum body-force det(J)         : %.3e\n',min_body_detJ);
fprintf('rcond(Ksolve)                     : %.3e\n',rcondKsolve);
fprintf('Rank at 1e-12 / 1e-14            : %d / %d of %d\n', ...
        rank_tol12,rank_tol14,2*nnode);
fprintf('Relative algebraic residual       : %.3e\n\n',algebraic_residual);

fprintf('Exact-geometry verification\n');
fprintf('  Exact / NURBS area              : %.12e / %.12e m^2\n',area_exact,area_nurbs);
fprintf('  Relative area error             : %.3e\n',area_rel_error);
fprintf('  Maximum rim-radius error        : %.3e m\n',err_rim);
fprintf('  Maximum interface mismatch      : %.3e m\n',interface_geom_mismatch);
fprintf('  Minimum geometry det(J)         : %.3e\n\n',min_geom_detJ);

fprintf('Load-resultant verification\n');
fprintf('  Applied resultant Fx/Fy         : %.6e / %.6e N\n',applied_resultant(1),applied_resultant(2));
fprintf('  Expected resultant Fx/Fy        : %.6e / %.6e N\n',expected_resultant(1),expected_resultant(2));
fprintf('  Relative resultant error        : %.3e\n\n',resultant_rel_error);

fprintf('Benchmark errors\n');
fprintf('  Relative L2 error in u          : %.3e\n',rel_L2_u);
fprintf('  Relative L2 error in v          : %.3e\n',rel_L2_v);
fprintf('  Maximum |u-u_exact|             : %.3e m\n',max_abs_u);
fprintf('  Maximum |v-v_exact|             : %.3e m\n',max_abs_v);
fprintf('  Relative L2 Cartesian stress    : %.3e\n',rel_L2_stress);
fprintf('  Relative L2 error sigma_rr      : %.3e\n',rel_L2_sigma_rr);
fprintf('  Relative L2 error sigma_tt      : %.3e\n',rel_L2_sigma_tt);
fprintf('  Maximum |tau_rt|                : %.3e Pa\n',max_abs_tau_rt);

fprintf('\nInterface interpretation\n');
fprintf('  Geometry-pulled cubic completeness is active; support/weights remain\n');
fprintf('  in the global parametric chart. Individual SF-gradient jump is reported.\n');

%% ========================================================================
%  13. VISUALISATION
% ========================================================================
%  Complete standard visualisation suite (post-solve, kept as local
%  functions): field contours (Cartesian + polar), exact-vs-NDM profile,
%  deformed grid, composite integration background, symmetry/loading
%  schematic.
if show_plots
    data = Recover_Plot(patches,mls,cbar,Cm,Ucoef,Vcoef,121);
    Plot_Fields(data,patches);
    Plot_Profile(patches,mls,cbar,Cm,Ucoef,Vcoef,E,nu,rho,omega,R0);
    Plot_Deformed(data,patches,node_xy,U,V,R0);
    Plot_Integration(patches,gcells,node_xy,gp);
    Plot_BC(patches,R0);
end

%% ========================================================================
%  RETURN STRUCTURE (for convergence / verification drivers)
% ========================================================================
R = struct( ...
    'eu',rel_L2_u,'ev',rel_L2_v,'es',rel_L2_stress, ...
    'load_error',resultant_rel_error,'rcondK',rcondKsolve, ...
    'residual',algebraic_residual, ...
    'interface_grad_jump',sf_max_interface_grad_jump); %#ok<NASGU>


%% ========================================================================
%  LOCAL FUNCTIONS
%  Only low-level math primitives (used throughout Sections 2-13) and
%  post-solve recovery/plotting utilities are kept as functions here.
% ========================================================================

function [u,v,S,Sp] = Exact_Rot(x,y,E,nu,rho,omega,R)
% Classical Lame-type solid rotating-disk solution (plane stress).
x = x(:); y = y(:);
r = hypot(x,y);
coef = rho*omega^2/8;

sr = coef*(3+nu)*(R^2-r.^2);
st = coef*((3+nu)*R^2-(1+3*nu)*r.^2);
ur = rho*omega^2*(1-nu)/(8*E)*r.*((3+nu)*R^2-(1+nu)*r.^2);

u = zeros(size(r));
v = u;
S = zeros(numel(r),3);

for k = 1:numel(r)
    if r(k) < 1e-14*R
        c = 1; s = 0;
    else
        c = x(k)/r(k); s = y(k)/r(k);
    end

    u(k) = ur(k)*c;
    v(k) = ur(k)*s;
    S(k,:) = [sr(k)*c^2+st(k)*s^2, sr(k)*s^2+st(k)*c^2, (sr(k)-st(k))*s*c];
end

Sp = [sr,st,zeros(size(sr))];
end

function [u,v,S] = Exact_Patch(x,y,Cm,strain)
% Exact linear-displacement, constant-stress patch-test field. Kept for
% interface parity with the other 3-patch quarter-disc benchmarks (not
% used in the rotating-disk load path).
exx = strain(1);
eyy = strain(2);
gxy = strain(3);

u = exx*x+0.5*gxy*y;
v = eyy*y+0.5*gxy*x;

sigma = Cm*strain;
S = repmat(sigma',numel(x),1);
end

function P = To_Polar(S,xy)
% Transform [sigma_xx,sigma_yy,tau_xy] to [sigma_rr,sigma_tt,tau_rt].
n = size(S,1);
P = zeros(n,3);

for k = 1:n
    x = xy(k,1);
    y = xy(k,2);
    r = hypot(x,y);

    if r < 1e-14
        c = 1; s = 0;
    else
        c = x/r; s = y/r;
    end

    sxx = S(k,1); syy = S(k,2); txy = S(k,3);
    P(k,:) = [c^2*sxx+s^2*syy+2*c*s*txy, ...
              s^2*sxx+c^2*syy-2*c*s*txy, ...
              c*s*(syy-sxx)+(c^2-s^2)*txy];
end
end

function [ze,H] = Global_Chart(ip,a,b,cbar)
% Bilinear blend from patch-local (a,b) to the topology-consistent global
% chart (z,e), using per-patch corner chart coordinates Q so that MLS
% support/weight is measured consistently across all three patches.
dbar = 1/sqrt(2);

switch ip
    case 1
        Q = [0,0; cbar,0; 0,cbar; cbar,cbar];
    case 2
        Q = [cbar,0; 1,0; cbar,cbar; dbar,dbar];
    case 3
        Q = [cbar,cbar; dbar,dbar; 0,cbar; 0,1];
    otherwise
        error('Global_Chart: invalid patch id.');
end

a = a(:); b = b(:);
alpha = (1-a).*(1-b);
beta  = a.*(1-b);
gamma = (1-a).*b;
delta = a.*b;

ze = alpha.*Q(1,:)+beta.*Q(2,:)+gamma.*Q(3,:)+delta.*Q(4,:);

if nargout > 1
    if numel(a) ~= 1
        error('Global_Chart: chart derivative requires a scalar (a,b).');
    end
    za = (1-b)*(Q(2,:)-Q(1,:))+b*(Q(4,:)-Q(3,:));
    zb = (1-a)*(Q(3,:)-Q(1,:))+a*(Q(4,:)-Q(2,:));
    H = [za;zb];
end
end

function p = PhysBasis(x,y)
p = [1;x;y;x^2;x*y;y^2;x^3;x^2*y;x*y^2;y^3];
end

function dp = PhysBasisDeriv(x,y,dx,dy)
dp = [0;dx;dy;2*x*dx;dx*y+x*dy;2*y*dy; ...
      3*x^2*dx;2*x*dx*y+x^2*dy;dx*y^2+2*x*y*dy;3*y^2*dy];
end

function P = NodePhysBasis(x,y)
P = [ones(size(x)),x,y,x.^2,x.*y,y.^2,x.^3,x.^2.*y,x.*y.^2,y.^3];
end

function [Nj,rcondA] = MLS_Value(z,e,x,y,mls)
% Shape-function values only (no derivatives), used for the interface
% shape-function-jump audit.
dz = z-mls.node_chart(:,1);
de = e-mls.node_chart(:,2);
w = exp(-(dz.^2+de.^2)/mls.scale^2);

P = NodePhysBasis(mls.node_xy(:,1),mls.node_xy(:,2));
p = PhysBasis(x,y);

A = P'*(w.*P);
B = P'.*w';

rcondA = rcond(A);
if rcondA < 1e-13
    error('MLS_Value: moment matrix nearly singular, rcond = %.3e.',rcondA);
end

Nj = p'*(A\B);
end

function [Nj,dNda,dNdb,Nx,Ny,rcondA] = MLS_Global(a,b,ip,mls,p,cbar)
% Geometry-pulled cubic MLS shape functions, evaluated in the global
% chart (z,e) with support/weight there, and physical derivatives pulled
% back through both the chart-blend Jacobian H and the NURBS Jacobian.
[ze,H] = Global_Chart(ip,a,b,cbar);
z = ze(1); e = ze(2);

[x,y,xa,xb,ya,yb] = NURBS_Surface(a,b,p);

dz = z-mls.node_chart(:,1);
de = e-mls.node_chart(:,2);
s2 = mls.scale^2;

w  = exp(-(dz.^2+de.^2)/s2);
wz = -2*dz/s2.*w;
we = -2*de/s2.*w;

wa = wz*H(1,1)+we*H(1,2);
wb = wz*H(2,1)+we*H(2,2);

P  = NodePhysBasis(mls.node_xy(:,1),mls.node_xy(:,2));
pv = PhysBasis(x,y);
pa = PhysBasisDeriv(x,y,xa,ya);
pb = PhysBasisDeriv(x,y,xb,yb);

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

X  = A\B;
Xa = A\(Ba-Aa*X);
Xb = A\(Bb-Ab*X);

Nj   = pv'*X;
dNda = pa'*X+pv'*Xa;
dNdb = pb'*X+pv'*Xb;

d = [xa,ya;xb,yb]\[dNda;dNdb];
Nx = d(1,:);
Ny = d(2,:);
end

function e = InterfaceMismatch(pA,sA,pB,sB,reversed)
% Maximum physical-coordinate mismatch between two patches along a
% nominally shared interface side (used only in the geometry audit).
e = 0;
cb = [0,1,0,1];

for ss = linspace(-1,1,301)
    [a1,b1] = Side_Map(cb,sA,ss);

    s2 = ss;
    if reversed
        s2 = -ss;
    end
    [a2,b2] = Side_Map(cb,sB,s2);

    [x1,y1] = NURBS_Surface(a1,b1,pA);
    [x2,y2] = NURBS_Surface(a2,b2,pB);

    e = max(e,hypot(x1-x2,y1-y2));
end
end

function [on_outer,on_xaxis,on_yaxis] = ClassifyBoundary(ip,side,cb)
% Classify a patch-local cell side as belonging to the outer rim, the
% x-axis, or the y-axis of the assembled quarter-disc geometry.
on_outer  = (ip==2 || ip==3) && side==2 && abs(cb(2)-1) < 1e-12;
on_xaxis  = (ip==1 || ip==2) && side==1 && abs(cb(3)) < 1e-12;
on_yaxis  = (ip==1 && side==4 && abs(cb(1)) < 1e-12) || ...
            (ip==3 && side==3 && abs(cb(4)-1) < 1e-12);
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
    node_ab,node_pid,patches,mls,cbar,Cm,Ucoef,Vcoef,min_rcondA)
nnode = size(node_ab,1);
U = zeros(nnode,1);
V = zeros(nnode,1);
stress_node = zeros(nnode,3);

for i = 1:nnode
    ip = node_pid(i);
    [Nj,~,~,Nx,Ny,rcondA] = MLS_Global(node_ab(i,1),node_ab(i,2),ip,mls,patches(ip),cbar);
    min_rcondA = min(min_rcondA,rcondA);

    U(i) = Nj*Ucoef;
    V(i) = Nj*Vcoef;

    strain = [Nx*Ucoef;Ny*Vcoef;Ny*Ucoef+Nx*Vcoef];
    stress_node(i,:) = (Cm*strain)';
end
end

function data = Recover_Plot(patches,mls,cbar,Cm,Ucoef,Vcoef,np)
data = repmat(struct('X',[],'Y',[],'U',[],'V',[],'Sxx',[],'Syy',[],'Txy',[], ...
                      'Srr',[],'Stt',[],'Trt',[]),1,3);

for ip = 1:3
    a_values = linspace(0,1,np);
    b_values = a_values;

    X = zeros(np); Y = X; U = X; V = X;
    Sxx = X; Syy = X; Txy = X;

    for j = 1:np
        for i = 1:np
            a = a_values(i);
            b = b_values(j);

            [x,y] = NURBS_Surface(a,b,patches(ip));
            [Nj,~,~,Nx,Ny] = MLS_Global(a,b,ip,mls,patches(ip),cbar);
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

    rr = hypot(X,Y);
    ct = ones(size(X));
    st = zeros(size(X));
    id = rr > 1e-14;
    ct(id) = X(id)./rr(id);
    st(id) = Y(id)./rr(id);

    Srr = ct.^2.*Sxx+st.^2.*Syy+2*ct.*st.*Txy;
    Stt = st.^2.*Sxx+ct.^2.*Syy-2*ct.*st.*Txy;
    Trt = ct.*st.*(Syy-Sxx)+(ct.^2-st.^2).*Txy;

    data(ip) = struct('X',X,'Y',Y,'U',U,'V',V,'Sxx',Sxx,'Syy',Syy,'Txy',Txy, ...
                       'Srr',Srr,'Stt',Stt,'Trt',Trt);
end
end

function Plot_Fields(data,patches)
figure('Color','w');
keys = {'U','V'};
titles = {'Displacement, u [m]','Displacement, v [m]'};

for k = 1:2
    subplot(1,2,k); hold on
    lev = Levels(data,keys{k},121);
    for ip = 1:3
        contourf(data(ip).X,data(ip).Y,data(ip).(keys{k}),lev,'LineStyle','none');
    end
    colormap(gca,jet); colorbar
    DrawBoundary(patches); DrawInterfaces(patches);
    axis equal tight; xlabel('x [m]'); ylabel('y [m]'); title(titles{k});
end
sgtitle('Quarter-disc 3-patch NDM-MLS - rotating disk');

figure('Color','w');
keys = {'Sxx','Syy','Txy'};
titles = {'\sigma_{xx} [Pa]','\sigma_{yy} [Pa]','\tau_{xy} [Pa]'};

for k = 1:3
    subplot(1,3,k); hold on
    lev = Levels(data,keys{k},121);
    for ip = 1:3
        contourf(data(ip).X,data(ip).Y,data(ip).(keys{k}),lev,'LineStyle','none');
    end
    colormap(gca,jet); colorbar
    DrawBoundary(patches); DrawInterfaces(patches);
    axis equal tight; xlabel('x [m]'); ylabel('y [m]'); title(titles{k});
end

figure('Color','w');
keys = {'Srr','Stt','Trt'};
titles = {'\sigma_{rr} [Pa]','\sigma_{\theta\theta} [Pa]','\tau_{r\theta} [Pa]'};

for k = 1:3
    subplot(1,3,k); hold on
    lev = Levels(data,keys{k},121);
    for ip = 1:3
        contourf(data(ip).X,data(ip).Y,data(ip).(keys{k}),lev,'LineStyle','none');
    end
    colormap(gca,jet); colorbar
    DrawBoundary(patches); DrawInterfaces(patches);
    axis equal tight; title(titles{k}); xlabel('x [m]'); ylabel('y [m]');
end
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

function Plot_Profile(patches,mls,cbar,Cm,Ucoef,Vcoef,E,nu,rho,omega,R)
r_line = linspace(0,R,181);
u_num = zeros(size(r_line)); v_num = u_num;
s1_num = u_num; s2_num = u_num;
u_ex = u_num; v_ex = u_num; s1_ex = u_num; s2_ex = u_num;
c = 0.5*R;

for k = 1:numel(r_line)
    x = r_line(k);
    if x <= c
        ip = 1; a = x/c; b = 0;
    else
        ip = 2; a = (x-c)/(R-c); b = 0;
    end

    [Nj,~,~,Nx,Ny] = MLS_Global(a,b,ip,mls,patches(ip),cbar);
    u_num(k) = Nj*Ucoef;
    v_num(k) = Nj*Vcoef;

    sigma = Cm*[Nx*Ucoef;Ny*Vcoef;Ny*Ucoef+Nx*Vcoef];
    s1_num(k) = sigma(1);
    s2_num(k) = sigma(2);

    [uu,vv,~,Sp] = Exact_Rot(x,0,E,nu,rho,omega,R);
    u_ex(k) = uu;
    v_ex(k) = vv;
    s1_ex(k) = Sp(1,1);
    s2_ex(k) = Sp(1,2);
end

figure('Color','w');
subplot(1,2,1)
plot(r_line,u_ex,'k--',r_line,u_num,'-',r_line,v_ex,'k:',r_line,v_num,'-.');
grid on; legend('u exact','u NDM','v exact','v NDM');
xlabel('r / x on \theta=0 [m]'); ylabel('Displacement [m]');

subplot(1,2,2)
plot(r_line,s1_ex,'k--',r_line,s1_num,'-',r_line,s2_ex,'k:',r_line,s2_num,'-.');
grid on; legend('stress 1 exact','stress 1 NDM','stress 2 exact','stress 2 NDM');
xlabel('r / x on \theta=0 [m]'); ylabel('Stress [Pa]');
end

function Plot_Deformed(data,patches,node_xy,U,V,R)
sc = 0.15*R/max(max(hypot(U,V)),eps);

figure('Color','w'); hold on
for ip = 1:3
    d = data(ip);

    for j = 1:10:size(d.X,1)
        plot(d.X(j,:),d.Y(j,:),'--','Color',[0.72 0.72 0.72],'LineWidth',0.6);
        plot(d.X(j,:)+sc*d.U(j,:),d.Y(j,:)+sc*d.V(j,:),'-','Color',[0.85 0 0],'LineWidth',0.9);
    end
    for i = 1:10:size(d.X,2)
        plot(d.X(:,i),d.Y(:,i),'--','Color',[0.72 0.72 0.72],'LineWidth',0.6);
        plot(d.X(:,i)+sc*d.U(:,i),d.Y(:,i)+sc*d.V(:,i),'-','Color',[0.85 0 0],'LineWidth',0.9);
    end
end

plot(node_xy(:,1),node_xy(:,2),'ko','MarkerSize',2.5);
DrawBoundary(patches); DrawInterfaces(patches);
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
            pts = zeros(18,2);
            tv = linspace(-1,1,18);

            for k = 1:18
                [a,b] = Side_Map(cb,side,tv(k));
                [pts(k,1),pts(k,2)] = NURBS_Surface(a,b,p);
            end

            if subs(ss).active(side)
                line_style = '-'; line_width = 0.6;
            else
                line_style = '--'; line_width = 0.45;
            end

            plot(pts(:,1),pts(:,2),'Color',[0.45 0.45 0.45], ...
                 'LineStyle',line_style,'LineWidth',line_width);

            if subs(ss).active(side)
                for ig = 1:numel(gp)
                    [a,b] = Side_Map(cb,side,gp(ig));
                    [x,y] = NURBS_Surface(a,b,p);
                    plot(x,y,'.k','MarkerSize',3);
                end
            end
        end
    end
end

plot(node_xy(:,1),node_xy(:,2),'ko','MarkerFaceColor','k','MarkerSize',3);
DrawBoundary(patches); DrawInterfaces(patches);
axis equal tight; xlabel('x [m]'); ylabel('y [m]');
title('NDM composite integration cells, Gauss points and patch interfaces');
end

function Plot_BC(patches,R)
figure('Color','w'); hold on
DrawBoundary(patches); DrawInterfaces(patches);

for r0 = [0.25,0.5,0.75]
    for th = deg2rad([15,30,45,60,75])
        x = r0*R*cos(th);
        y = r0*R*sin(th);
        quiver(x,y,0.07*r0*cos(th),0.07*r0*sin(th),0,'k');
    end
end

title('Symmetry axes, traction-free rim and centrifugal body force');
axis equal tight; xlabel('x [m]'); ylabel('y [m]');
end

function DrawBoundary(patches)
for q = [1,1; 2,1; 2,2; 3,2; 1,4; 3,3]'
    ip = q(1); s = q(2);
    PlotPatchSide(patches(ip),s,'k','-',1);
end
end

function DrawInterfaces(patches)
for q = [1,2; 1,3; 2,3]'
    ip = q(1); s = q(2);
    PlotPatchSide(patches(ip),s,[0.25 0.25 0.25],'--',0.8);
end
end

function PlotPatchSide(p,side,color,line_style,line_width)
pts = zeros(100,2);
tv = linspace(-1,1,100);

for k = 1:100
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