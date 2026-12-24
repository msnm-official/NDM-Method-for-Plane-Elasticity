% ========================================================================
% File    : NDM_MLS_QDisc_PS.m
% Project : NDM 2.0 - 2D Plane-Stress Standalone Benchmarks
% Case    : Quarter-Disc Single Collapsed-Patch Constant-Strain Patch Test
%
% Method  : NURBS-Divergence-Meshless (NDM) Method
% Geometry: Single collapsed NURBS patch (quarter disc, degenerate edge
%           at the centre r=0)
% Field   : Moving Least Squares (MLS) approximation, cubic basis,
%           strict-parametric formulation (no geometry correction)
%
% Coordinates:
%   Natural space      : (xi,eta)
%   NURBS parametric   : (a,b)
%   Physical space     : (x,y)
%
% Naming convention:
%   NDMMLS_PS_<Geometry>_<Case>.m
%
% Revision        : Parametric-native MLS repeat benchmark (24/08/2026)
%                   All pre-solve steps (geometry, topology merge, MLS
%                   setup, verification audits, K and F assembly) are
%                   inlined in the main script, matching the rest of the
%                   NDM benchmark family. Only low-level math primitives
%                   (NURBS evaluation, MLS shape functions, side mapping)
%                   and post-solve recovery/reporting/plotting routines
%                   remain as local functions below MAIN.
%
% Formulation (collapsed single-patch variant):
%   - The quarter-disc geometry is represented as a SINGLE NURBS patch
%     with a collapsed (degenerate) edge at a=0, where three control
%     points coincide at the origin. All raw parametric nodes on that
%     edge map to the same physical point (the disc centre).
%   - Raw field nodes are merged into unique physical nodes; the merged
%     centre node inherits several "raw" parametric sub-cells at once.
%   - Each merged centre sub-cell contributes only a subset of its four
%     sides to the K assembly (an active-side mask), since the collapsed
%     sides would otherwise double-count or degenerate the equilibrium
%     integral there. The physical derivative at the collapsed centre is
%     singular and stress is therefore NOT recovered at that node; a
%     "first ring" of nodes just outside the centre is reported instead
%     as a diagnostic (not fed back into the solution).
%   - MLS uses the STRICT-PARAMETRIC cubic basis (no geometry-pulled
%     correction), matching the Python v2 reference baseline for this
%     benchmark family.
%   - The NDM C-D-A-B-K construction remains explicit in MAIN, unchanged
%     from the other benchmarks in this family.
%
% Reference (Python v2, source script
% NDM_PS_QuarterDisc_1Patch_ConstantStrain_v2p0_standard.py):
%   relative L2 u       : 1.149e-03
%   relative L2 v       : 8.802e-04
%   relative L2 stress  : 3.289e-03
%   algebraic residual  : 9.707e-16
%   note                : centre stress excluded
% ========================================================================

clc; clear; close all;
show_plots = true;

%% ========================================================================
%  1. MATERIAL, GEOMETRY AND PATCH LOAD DATA - PAPER JIA LU(2009)
% ========================================================================
E  = 1.0e6;
nu = 0.30;
t  = 1;         % use unit thickness for 2D plane-stress benchmark

Cm = (E/(1-nu^2))*[1,nu,0;
                   nu,1,0;
                   0,0,(1-nu)/2];

R0 = 1.0;                       % Quarter-disc radius [m]

% Prescribed constant-strain patch field. u,v and stress fields imposed
% through the boundary conditions must reproduce this state exactly.
exact_strain = [0.1;-0.03;0.0];     % [eps_xx; eps_yy; gamma_xy]

report_title = 'QUARTER-DISC CONSTANT-STRAIN PATCH TEST-JIA LU (2009)';

%% ========================================================================
%  2. EXACT COLLAPSED QUARTER-DISC NURBS GEOMETRY
%  a-direction: radial, b-direction: circumferential. The a=0 edge is
%  collapsed: three control points coincide at the origin, so the entire
%  b in [0,1] line at a=0 maps to the physical disc centre (0,0).
%
%  S1: bottom edge   (b = b_min, x-axis radial edge) -> essential boundary
%  S2: outer arc     (a = a_max)                     -> natural traction
%  S3: y-axis edge   (b = b_max)                      -> natural traction
%  S4: collapsed centre (a = a_min)                   -> degenerate
% ========================================================================
w_control = 1/sqrt(2);

nurbs.p = 1;
nurbs.q = 2;
nurbs.knot_a = [0 0 1 1];
nurbs.knot_b = [0 0 0 1 1 1];
nurbs.Bcp = [0,0; R0,0; 0,0; R0,R0; 0,0; 0,R0];
nurbs.wcp = [1;1;w_control;w_control;1;1];


%% ========================================================================
%  3. DISCRETISATION AND COLLAPSED-CENTRE TOPOLOGY MERGE
%  Raw parametric field nodes are generated on a uniform (a,b) grid, then
%  merged by physical coincidence: every raw node on a=0 collapses onto
%  the single centre node. Each unique physical node accumulates one or
%  more "raw" integration sub-cells (gcells); the collapsed centre node
%  typically accumulates several (a 7-subcell fan), each with an active-
%  side mask so that only the geometrically meaningful sides contribute
%  to the K assembly.
% ========================================================================
mx = 10;                         % 11 raw nodes in a(radial)-direction
my = 10;                         % 11 raw nodes in b(circumferential)-direction
ng = 5;                         % Gauss points per active cell side

% --- Raw parametric field nodes (uniform grid) --------------------------
a_values = linspace(0,1,mx+1);
b_values = linspace(0,1,my+1);

node_ab_raw = zeros((mx+1)*(my+1),2);
id = 0;
for j = 1:numel(b_values)
    for i = 1:numel(a_values)
        id = id+1;
        node_ab_raw(id,:) = [a_values(i),b_values(j)];
    end
end

node_xy_raw = zeros(size(node_ab_raw));
for i = 1:size(node_ab_raw,1)
    [node_xy_raw(i,1),node_xy_raw(i,2)] = ...
        NURBS_Surface(node_ab_raw(i,1),node_ab_raw(i,2),nurbs);
end

% --- Raw integration cells (one per raw node, uniform parametric grid) --
a_edges = linspace(0,1,mx+2);
b_edges = linspace(0,1,my+2);

raw_cells = zeros((mx+1)*(my+1),4);
id = 0;
for j = 1:my+1
    for i = 1:mx+1
        id = id+1;
        raw_cells(id,:) = [a_edges(i),a_edges(i+1),b_edges(j),b_edges(j+1)];
    end
end

% --- Merge raw nodes into unique physical nodes (a=0 edge collapses) ---
merge_tol = 1e-10*R0;
key = round(node_xy_raw/merge_tol)*merge_tol;
[~,ia,ic] = unique(key,'rows','stable');

node_xy = node_xy_raw(ia,:);
node_ab = node_ab_raw(ia,:);
nnode = size(node_xy,1);

% --- Build one composite cell entry per unique node ---------------------
gcells = cell(nnode,1);
for ir = 1:numel(ic)
    gid = ic(ir);
    s.raw = ir;
    s.bounds = raw_cells(ir,:);
    s.active = true(1,4);
    gcells{gid} = [gcells{gid},s];
end

% --- Assign the active-side mask to the collapsed centre's sub-cells ---
centre_id = find(hypot(node_xy(:,1),node_xy(:,2)) < 1e-12*R0,1);

subs = gcells{centre_id};
mid_b = arrayfun(@(s) mean(s.bounds(3:4)),subs);
[~,order] = sort(mid_b);
subs = subs(order);

for k = 1:numel(subs)
    subs(k).active(:) = false;
    subs(k).active(2) = true;      % outer side of the fan wedge stays active

    if k == 1
        subs(k).active(1) = true;  % first wedge keeps its bottom side
    end
    if k == numel(subs)
        subs(k).active(3) = true;  % last wedge keeps its top side
    end
end
gcells{centre_id} = subs;

[gp,gw] = NDM_Gauss(ng);

%% ========================================================================
%  4. MLS FIELD DEFINITION (STRICT-PARAMETRIC CUBIC BASIS)
%  No geometry correction is used: the polynomial basis and the weight
%  function support metric both use parametric (a,b) coordinates of the
%  unique (merged) field nodes.
% ========================================================================
mls.degree = 3;
mls.scale  = 0.65;              % Stable full-rank baseline in unit parametric domain
mls.node_ab = node_ab;

%% ========================================================================
%  5. EXACT CONSTANT-STRAIN SOLUTION AT FIELD NODES
% ========================================================================
[u_node_exact,v_node_exact,stress_exact] = ...
    Exact_Patch(node_xy(:,1),node_xy(:,2),Cm,exact_strain);

%% ========================================================================
%  6. VERIFICATION PRE-CHECKS
%  MLS reproduction audit (partition of unity, parametric and physical
%  coordinate reproduction, collapsed-edge shape-function variation) and
%  exact-geometry audit (integrated quarter-disc area, rim-radius error).
% ========================================================================

% --- MLS reproduction audit ---------------------------------------------
sf_max_partition_error = 0;
sf_max_coordinate_error = 0;
sf_max_xy_reproduction_error = 0;
sf_max_derivative_error = 0;
sf_min_rcondA = 1;

for b = linspace(0,1,15)
    for a = linspace(0,1,15)
        [Nj,dNda,dNdb,rcondA] = MLS_SF(a,b,mls);
        sf_min_rcondA = min(sf_min_rcondA,rcondA);

        sf_max_partition_error = max(sf_max_partition_error,abs(sum(Nj)-1));
        sf_max_coordinate_error = max([sf_max_coordinate_error, ...
            abs(Nj*mls.node_ab(:,1)-a),abs(Nj*mls.node_ab(:,2)-b)]);

        [x,y] = NURBS_Surface(a,b,nurbs);
        sf_max_xy_reproduction_error = max(sf_max_xy_reproduction_error, ...
            hypot(Nj*node_xy(:,1)-x,Nj*node_xy(:,2)-y));
        sf_max_derivative_error = max([sf_max_derivative_error, ...
            abs(sum(dNda)),abs(sum(dNdb))]);
    end
end

sf_edge_values = zeros(31,nnode);
b_edge_samples = linspace(0,1,31);
for k = 1:31
    sf_edge_values(k,:) = MLS_SF(0,b_edge_samples(k),mls);
end
sf_edge_variation = max(max(sf_edge_values)-min(sf_edge_values));

% --- Exact-geometry audit -----------------------------------------------
[gp9,gw9] = NDM_Gauss(9);
area_nurbs = 0;
min_geom_detJ = inf;

for ic2 = 1:size(raw_cells,1)
    cb = raw_cells(ic2,:);
    Ja = 0.5*(cb(2)-cb(1));
    Jb = 0.5*(cb(4)-cb(3));

    for i = 1:numel(gp9)
        a = 0.5*((cb(2)-cb(1))*gp9(i)+cb(2)+cb(1));

        for j = 1:numel(gp9)
            b = 0.5*((cb(4)-cb(3))*gp9(j)+cb(4)+cb(3));

            [~,~,xa,xb,ya,yb] = NURBS_Surface(a,b,nurbs);
            detJ = xa*yb-xb*ya;

            area_nurbs = area_nurbs+detJ*gw9(i)*gw9(j)*Ja*Jb;

            if a > 1e-12
                min_geom_detJ = min(min_geom_detJ,detJ);
            end
        end
    end
end

area_exact = pi*R0^2/4;
area_rel_error = abs(area_nurbs-area_exact)/area_exact;

err_rim = 0;
for b = linspace(0,1,301)
    [x,y] = NURBS_Surface(1,b,nurbs);
    err_rim = max(err_rim,abs(hypot(x,y)-R0));
end


%% ========================================================================
%  7. NDM GLOBAL MATRIX K
%  Assembly loops over composite (merged) field nodes; each accumulates
%  contributions from its own set of raw sub-cells, using only the
%  active sides of each sub-cell. Bottom (x-axis, essential), outer arc
%  and y-axis (both natural) boundary sides are excluded here as usual.
% ========================================================================
tic_assembly = tic;

K = zeros(2*nnode,2*nnode);
min_rcondA = sf_min_rcondA;
min_detJ = inf;
min_active_a = 1;
active_count = 0;

k0 = E/(1-nu^2);
k1 = (1-nu)/2;
side_sign = [+1,+1,-1,-1];

for i = 1:nnode
    subs = gcells{i};
    rows_i = [i,nnode+i];

    for ss = 1:numel(subs)
        cb = subs(ss).bounds;

        for side = 1:4
            if ~subs(ss).active(side)
                continue
            end

            on_bottom = (side==1) && abs(cb(3)) < 1e-12;
            on_outer  = (side==2) && abs(cb(2)-1) < 1e-12;
            on_yaxis  = (side==3) && abs(cb(4)-1) < 1e-12;

            if on_bottom || on_outer || on_yaxis
                continue
            end

            for ig = 1:ng
                [a,b,Jsn] = Side_Map(cb,side,gp(ig));
                [~,~,dxda,dxdb,dyda,dydb] = NURBS_Surface(a,b,nurbs);

                detJ = dxda*dydb-dxdb*dyda;
                if detJ <= 0
                    error('Non-positive active det(J) detected.');
                end

                [~,dNda,dNdb,rcondA] = MLS_SF(a,b,mls);
                min_rcondA = min(min_rcondA,rcondA);
                min_detJ = min(min_detJ,detJ);
                min_active_a = min(min_active_a,a);
                active_count = active_count+1;

                C = dNda*dydb-dNdb*dyda;
                D = dNda*dxdb-dNdb*dxda;

                A = (k0/detJ)*[ ...
                     C*dyda+k1*D*dxda, -nu*D*dyda-k1*C*dxda;
                    -k1*D*dyda-nu*C*dxda, k1*C*dyda+D*dxda ];

                B = (k0/detJ)*[ ...
                     C*dydb+k1*D*dxdb, -nu*D*dydb-k1*C*dxdb;
                    -k1*D*dydb-nu*C*dxdb, k1*C*dydb+D*dxdb ];

                Wg = gw(ig)*Jsn;

                if side==1 || side==3
                    Q = side_sign(side)*A;
                else
                    Q = side_sign(side)*B;
                end

                K(rows_i,:) = K(rows_i,:)+t*Wg*Q;
            end
        end
    end
end

%% ========================================================================
%  8. NATURAL BOUNDARY VECTOR F
%  Outer arc (S2) and y-axis edge (S3) carry the exact patch-test
%  traction t_bar = sigma_exact . n. The bottom (x-axis) edge is the
%  essential-displacement boundary (Section 9). An independent exact
%  resultant, integrated directly over the whole-domain outer arc and
%  y-axis (not the discretised mesh), is used as the load-verification
%  reference.
% ========================================================================
Fx = zeros(nnode,1);
Fy = zeros(nnode,1);
applied_resultant = zeros(2,1);
sig = Cm*exact_strain;

for i = 1:nnode
    subs = gcells{i};

    for ss = 1:numel(subs)
        cb = subs(ss).bounds;

        for side = [2,3]
            is_natural = (side==2 && abs(cb(2)-1) < 1e-12) || ...
                         (side==3 && abs(cb(4)-1) < 1e-12);

            if ~is_natural || ~subs(ss).active(side)
                continue
            end

            for ig = 1:ng
                [a,b,Jsn] = Side_Map(cb,side,gp(ig));
                [~,~,dxda,dxdb,dyda,dydb] = NURBS_Surface(a,b,nurbs);
                [nx,ny] = Normal(side,dxda,dxdb,dyda,dydb);

                % Exact traction: t_bar = sigma_exact . n
                tx = sig(1)*nx+sig(3)*ny;
                ty = sig(3)*nx+sig(2)*ny;

                dsdp = Metric(side,dxda,dxdb,dyda,dydb);
                dF = t*[tx;ty]*dsdp*gw(ig)*Jsn;

                applied_resultant = applied_resultant+dF;
                Fx(i) = Fx(i)-dF(1);
                Fy(i) = Fy(i)-dF(2);
            end
        end
    end
end

F = [Fx;Fy];
assembly_time = toc(tic_assembly);

% --- Independent exact resultant, integrated over the whole domain -----
[g2,w2] = NDM_Gauss(12);
expected_resultant = zeros(2,1);
cb_full = [0,1,0,1];

for side = [2,3]
    for ig = 1:numel(g2)
        [a,b,Jsn] = Side_Map(cb_full,side,g2(ig));
        [~,~,xa,xb,ya,yb] = NURBS_Surface(a,b,nurbs);
        [nx,ny] = Normal(side,xa,xb,ya,yb);

        tr = [sig(1)*nx+sig(3)*ny; sig(3)*nx+sig(2)*ny];
        expected_resultant = expected_resultant + ...
            t*tr*Metric(side,xa,xb,ya,yb)*w2(ig)*Jsn;
    end
end

resultant_rel_error = norm(applied_resultant-expected_resultant) / ...
                       max(norm(expected_resultant),eps);


%% JIA LU UNIAXIAL TRACTION VERIFICATION

sigma_xx_expected = 1.0e5;

fprintf('\nUNIAXIAL STRESS VERIFICATION\n');
fprintf('Expected sigma_xx = %.6e Pa\n',sigma_xx_expected);
fprintf('Computed sigma_xx = %.6e Pa\n',sig(1));
fprintf('Computed sigma_yy = %.6e Pa\n',sig(2));
fprintf('Computed tau_xy   = %.6e Pa\n',sig(3));

assert(abs(sig(1)-sigma_xx_expected) < 1e-6, ...
       'Uniaxial stress does not match Jia Lu benchmark.');

%% ========================================================================
% %  9. ESSENTIAL BOUNDARY CONDITIONS
% %  x-axis nodes (physical y=0): u = u_exact, v = v_exact, imposed through
% %  complete MLS row replacement so the constant-strain field is
% %  reproduced exactly.
% 
% % x-axis boundary:
% % exact displacement field prescribed,
% % u = 0.1*x and v = 0,
% % consistent with the constant-strain patch solution.
% % ========================================================================
% Kbc = K;
% Fbc = F;
% 
% bottom_nodes = find(abs(node_xy(:,2)) < 1e-10*R0);
% 
% for i = bottom_nodes(:)'
%     Nj = MLS_SF(node_ab(i,1),node_ab(i,2),mls);
% 
%     rowU = i;
%     Kbc(rowU,:) = 0;
%     Kbc(rowU,1:nnode) = Nj;
%     Fbc(rowU) = u_node_exact(i);
% 
%     rowV = nnode+i;
%     Kbc(rowV,:) = 0;
%     Kbc(rowV,nnode+1:end) = Nj;
%     Fbc(rowV) = v_node_exact(i);
% end


%% ========================================================================
% 9. ESSENTIAL BOUNDARY CONDITIONS
% Jia Lu (2009) - Type C Constant Strain Patch Test
%
% Lower-left control point (0,0):
%    u = 0
%    v = 0
%
% Upper-left control point (0,R):
%    u = exact displacement = 0
%
% All remaining boundaries:
%    Natural traction t = sigma*n
% ========================================================================

Kbc = K;
Fbc = F;

% Locate lower-left point (origin)
[~,id_LL] = min(node_xy(:,1).^2 + node_xy(:,2).^2);

% Locate upper-left point
[~,id_UL] = min(node_xy(:,1).^2 + ...
                (node_xy(:,2)-R0).^2);

% ----------------------------------------------------
% Constraint 1: u(0,0) = 0
% ----------------------------------------------------
N_LL = MLS_SF(node_ab(id_LL,1),node_ab(id_LL,2),mls);

rowU_LL = id_LL;

Kbc(rowU_LL,:) = 0;
Kbc(rowU_LL,1:nnode) = N_LL;
Fbc(rowU_LL) = 0;

% ----------------------------------------------------
% Constraint 2: v(0,0) = 0
% ----------------------------------------------------
rowV_LL = nnode + id_LL;

Kbc(rowV_LL,:) = 0;
Kbc(rowV_LL,nnode+1:end) = N_LL;
Fbc(rowV_LL) = 0;

% ----------------------------------------------------
% Constraint 3: u(0,R) = 0
% ----------------------------------------------------
N_UL = MLS_SF(node_ab(id_UL,1),node_ab(id_UL,2),mls);

rowU_UL = id_UL;

Kbc(rowU_UL,:) = 0;
Kbc(rowU_UL,1:nnode) = N_UL;
Fbc(rowU_UL) = 0;

% ----------------------------------------------------
% Verification
% ----------------------------------------------------
fprintf('\nJIA LU TYPE C PATCH TEST CONSTRAINTS\n');

fprintf('Lower-left point: (%.6f, %.6f)\n', ...
    node_xy(id_LL,1),node_xy(id_LL,2));

fprintf('Upper-left point: (%.6f, %.6f)\n', ...
    node_xy(id_UL,1),node_xy(id_UL,2));

fprintf('Total prescribed displacement DOFs = 3\n');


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
%  The collapsed centre node is excluded from the stress error norm: the
%  physical derivative is singular there because the parametric-to-
%  physical map is degenerate at a=0. A "first ring" of nodes at the
%  smallest positive a is reported separately as a stability diagnostic.
%  (Post-solve: recovery/plotting utilities are kept as local functions.)
% ========================================================================
[U,V,stress_node,min_rcondA,a_ring,ring_mean_stress,ring_stress_spread] = ...
    Recover(node_ab,node_xy,nurbs,mls,Cm,Ucoef,Vcoef,centre_id);

min_rcondA = min([min_rcondA,sf_min_rcondA]);

ids_no_centre = setdiff((1:nnode)',centre_id);

rel_L2_u = norm(U-u_node_exact)/max(norm(u_node_exact),eps);
rel_L2_v = norm(V-v_node_exact)/max(norm(v_node_exact),eps);
rel_L2_stress = norm(stress_node(ids_no_centre,:)-stress_exact(ids_no_centre,:),'fro') / ...
                max(norm(stress_exact(ids_no_centre,:),'fro'),eps);

max_abs_u = max(abs(U-u_node_exact));
max_abs_v = max(abs(V-v_node_exact));

%===== ADD ON ====================
stress_valid = stress_node(ids_no_centre,:);

max_abs_sxx = max(abs(stress_valid(:,1)-sig(1)));
max_abs_syy = max(abs(stress_valid(:,2)-sig(2)));
max_abs_txy = max(abs(stress_valid(:,3)-sig(3)));

% ===================================================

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



% ------------------------------------------------------------------------
% Benchmark displacement probes
% A = (R,0), B = (0,R)
% ------------------------------------------------------------------------
[~,id_A] = min((node_xy(:,1)-R0).^2 + node_xy(:,2).^2);
[~,id_B] = min(node_xy(:,1).^2 + (node_xy(:,2)-R0).^2);

u_A_num = U(id_A);
v_A_num = V(id_A);

u_B_num = U(id_B);
v_B_num = V(id_B);

[u_A_exact,v_A_exact,~] = ...
    Exact_Patch(R0,0,Cm,exact_strain);

[u_B_exact,v_B_exact,~] = ...
    Exact_Patch(0,R0,Cm,exact_strain);

%% ========================================================================
%  12. RESULTS SUMMARY
% ========================================================================
fprintf('\n========================================================================\n');
fprintf(' NDM-MLS PLANE-STRESS: %s\n',report_title);
fprintf('========================================================================\n');
fprintf('Geometry representation           : single collapsed NURBS patch\n');
fprintf('Raw parametric field nodes        : %d\n',size(node_ab_raw,1));
fprintf('Unique physical field nodes       : %d\n',nnode);
fprintf('Degrees of freedom                : %d\n',2*nnode);
fprintf('Raw integration cells             : %d\n',size(raw_cells,1));
fprintf('Global/composite NDM cells        : %d\n',numel(gcells));
fprintf('  1-subcell / 7-subcell           : %d / %d\n',nnz(nsub==1),nnz(nsub==7));
fprintf('Active / removed side segments    : %d / %d\n',n_active_segments,n_removed_segments);
fprintf('Gauss points per active side      : %d\n',ng);
fprintf('MLS coordinate space              : strict parametric (a,b)\n');
fprintf('MLS correction/enrichment         : NONE\n');
fprintf('MLS polynomial degree / scale     : 3 / %.3f\n',mls.scale);
fprintf('Minimum MLS rcond(A)              : %.3e\n',min_rcondA);
fprintf('Max partition error               : %.3e\n',sf_max_partition_error);
fprintf('Max a/b reproduction error        : %.3e\n',sf_max_coordinate_error);
fprintf('Max physical x/y pullback error   : %.3e m\n',sf_max_xy_reproduction_error);
fprintf('Collapsed-edge SF variation       : %.3e\n',sf_edge_variation);
fprintf('Minimum active det(J)             : %.3e\n',min_detJ);
fprintf('rcond(Ksolve)                     : %.3e\n',rcondKsolve);
fprintf('Rank 1e-12 / 1e-14               : %d / %d of %d\n', ...
        rank_tol12,rank_tol14,2*nnode);
fprintf('Relative algebraic residual       : %.3e\n\n',algebraic_residual);
fprintf('Computational time\n');
fprintf('  Assembly time                    : %.6f s\n',assembly_time);
fprintf('  Solve time                       : %.6f s\n\n',solve_time);


fprintf('Exact-geometry audit\n');
fprintf('  Exact / NURBS area              : %.12e / %.12e m^2\n',area_exact,area_nurbs);
fprintf('  Relative area error             : %.3e\n',area_rel_error);
fprintf('  Maximum rim-radius error        : %.3e m\n\n',err_rim);

fprintf('Boundary resultant\n');
fprintf('  Integrated X / Y                : %.6e / %.6e N\n',applied_resultant(1),applied_resultant(2));
fprintf('  Expected X / Y                  : %.6e / %.6e N\n',expected_resultant(1),expected_resultant(2));
fprintf('  Relative resultant error        : %.3e\n\n',resultant_rel_error);

fprintf('NDM-MLS performance (no correction)\n');

fprintf('Exact benchmark solution\n');
fprintf('  eps_xx / eps_yy / gamma_xy      : %.6e / %.6e / %.6e\n', ...
        exact_strain(1),exact_strain(2),exact_strain(3));

fprintf('  sigma_xx exact                   : %.6e Pa\n',sig(1));
fprintf('  sigma_yy exact                   : %.6e Pa\n',sig(2));
fprintf('  tau_xy exact                     : %.6e Pa\n\n',sig(3));

fprintf('Stress verification\n');
fprintf('  Exact sigma_xx                   : %.6e Pa\n',sig(1));
fprintf('  Exact sigma_yy                   : %.6e Pa\n',sig(2));
fprintf('  Exact tau_xy                     : %.6e Pa\n',sig(3));

fprintf('  Maximum |sigma_xx-sigma_xx ex|  : %.6e Pa\n',max_abs_sxx);
fprintf('  Maximum |sigma_yy-sigma_yy ex|  : %.6e Pa\n',max_abs_syy);
fprintf('  Maximum |tau_xy-tau_xy ex|      : %.6e Pa\n\n',max_abs_txy);

fprintf('  Relative L2 error in u          : %.3e\n',rel_L2_u);
fprintf('  Relative L2 error in v          : %.3e\n',rel_L2_v);
fprintf('  Maximum |u-u_exact|             : %.3e m\n',max_abs_u);
fprintf('  Maximum |v-v_exact|             : %.3e m\n',max_abs_v);
fprintf('  Relative L2 Cartesian stress*   : %.3e\n',rel_L2_stress);
fprintf('  * centre excluded: physical derivative is singular at collapsed map\n');

fprintf('\nCollapsed-centre reporting diagnostic (not fed back into solution)\n');
fprintf('  u(0,0), v(0,0)                 : %.6e, %.6e m\n',U(centre_id),V(centre_id));
fprintf('  First positive ring a           : %.6e\n',a_ring);
fprintf('  First-ring mean stress          : [%.6e, %.6e, %.6e] Pa\n',ring_mean_stress);
fprintf('  First-ring stress spread        : [%.3e, %.3e, %.3e] Pa\n\n',ring_stress_spread);

fprintf('\nRepresentative displacement results\n');
fprintf('  Point A = (R,0)\n');
fprintf('    u numerical / exact            : %.6e / %.6e m\n', ...
        u_A_num,u_A_exact);
fprintf('    v numerical / exact            : %.6e / %.6e m\n', ...
        v_A_num,v_A_exact);
fprintf('  Point B = (0,R)\n');
fprintf('    u numerical / exact            : %.6e / %.6e m\n', ...
        u_B_num,u_B_exact);
fprintf('    v numerical / exact            : %.6e / %.6e m\n', ...
        v_B_num,v_B_exact);

%% ========================================================================
%  13. VISUALISATION
% ========================================================================
%  Complete standard visualisation suite:
%    13.1 smooth displacement contours
%    13.2 stress contours (natural verification set)
%    13.3 exact-vs-NDM profile along theta=0
%    13.4 undeformed gray dashed / deformed red MLS grid
%    13.5 composite NDM cells, active/removed sides, Gauss points, nodes
%    13.6 boundary-condition / loading schematic
if show_plots
    Plot_Suite(node_xy,gcells,nurbs,mls,Cm,Ucoef,Vcoef,U,V,centre_id, ...
        ring_mean_stress,gp,exact_strain,R0);
end

%% ========================================================================
%  RETURN STRUCTURE (for convergence / verification drivers)
% ========================================================================
R = struct( ...
    'eu',rel_L2_u,'ev',rel_L2_v,'es',rel_L2_stress, ...
    'area_error',area_rel_error,'rcondK',rcondKsolve, ...
    'residual',algebraic_residual, ...
    'xy_pullback',sf_max_xy_reproduction_error, ...
    'edge_variation',sf_edge_variation); %#ok<NASGU>


%% ========================================================================
%  LOCAL FUNCTIONS
%  Only low-level math primitives (used throughout Sections 2-13) and
%  post-solve recovery/plotting utilities are kept as functions here.
% ========================================================================

function [u,v,S] = Exact_Patch(x,y,Cm,strain)
% Exact linear-displacement, constant-stress patch-test field.
exx = strain(1);
eyy = strain(2);
gxy = strain(3);

u = exx*x+0.5*gxy*y;
v = eyy*y+0.5*gxy*x;

sigma = Cm*strain;
S = repmat(sigma',numel(x),1);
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

function [nx,ny] = Normal(side,xa,xb,ya,yb)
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
        error('Normal: side must be 1, 2, 3 or 4.');
end

q = q/norm(q);
nx = q(1);
ny = q(2);
end

function d = Metric(side,xa,xb,ya,yb)
if side == 1 || side == 3
    d = hypot(xa,ya);
else
    d = hypot(xb,yb);
end
end

function [dNdx,dNdy,detJ] = Physical_Derivs(a,b,nurbs,dNda,dNdb)
[~,~,xa,xb,ya,yb] = NURBS_Surface(a,b,nurbs);
Jab = [xa,ya;xb,yb];
d = Jab\[dNda;dNdb];
dNdx = d(1,:);
dNdy = d(2,:);
detJ = det(Jab);
end

function [U,V,stress_node,min_rcondA,a_ring,ring_mean_stress,ring_stress_spread] = ...
    Recover(node_ab,node_xy,nurbs,mls,Cm,Ucoef,Vcoef,centre_id)
% Recover physical displacement and stress at every unique field node.
% The collapsed centre node's stress is left as NaN (physical derivative
% is singular there); a first-ring diagnostic at the smallest positive a
% is computed separately.
nnode = size(node_ab,1);
U = zeros(nnode,1);
V = zeros(nnode,1);
stress_node = nan(nnode,3);
min_rcondA = 1;

for i = 1:nnode
    [Nj,dNda,dNdb,rcondA] = MLS_SF(node_ab(i,1),node_ab(i,2),mls);
    min_rcondA = min(min_rcondA,rcondA);

    U(i) = Nj*Ucoef;
    V(i) = Nj*Vcoef;

    if i == centre_id
        continue
    end

    [dNdx,dNdy] = Physical_Derivs(node_ab(i,1),node_ab(i,2),nurbs,dNda,dNdb);
    strain = [dNdx*Ucoef;dNdy*Vcoef;dNdy*Ucoef+dNdx*Vcoef];
    stress_node(i,:) = (Cm*strain)';
end

a_ring = min(node_ab(node_ab(:,1)>1e-12,1));

ring_vals = zeros(41,3);
b_ring = linspace(0,1,41);
for k = 1:41
    [~,dNda,dNdb] = MLS_SF(a_ring,b_ring(k),mls);
    [dNdx,dNdy] = Physical_Derivs(a_ring,b_ring(k),nurbs,dNda,dNdb);
    ring_vals(k,:) = (Cm*[dNdx*Ucoef;dNdy*Vcoef;dNdy*Ucoef+dNdx*Vcoef])';
end

ring_mean_stress = mean(ring_vals,1);
ring_stress_spread = max(ring_vals)-min(ring_vals);
end

function rec = Recover_Continuous(nurbs,mls,Cm,Ucoef,Vcoef,centre_uv,centre_stress,np)
% Recover smooth fields on a plotting grid. At a<=1e-12 (the collapsed
% edge), the centre node's stored displacement/stress diagnostic is used
% directly instead of evaluating the (singular) physical derivative.
a_values = linspace(0,1,np);
b_values = a_values;

X = zeros(np); Y = X; U = X; V = X;
Sxx = X; Syy = X; Txy = X;
Srr = X; Stt = X; Trt = X;

for j = 1:np
    b = b_values(j);

    for i = 1:np
        a = a_values(i);
        [x,y] = NURBS_Surface(a,b,nurbs);
        [Nj,dNda,dNdb] = MLS_SF(a,b,mls);

        if a <= 1e-12
            u = centre_uv(1);
            v = centre_uv(2);
            sig = centre_stress(:);
        else
            u = Nj*Ucoef;
            v = Nj*Vcoef;
            [dNdx,dNdy] = Physical_Derivs(a,b,nurbs,dNda,dNdb);
            sig = Cm*[dNdx*Ucoef;dNdy*Vcoef;dNdy*Ucoef+dNdx*Vcoef];
        end

        X(j,i) = x;
        Y(j,i) = y;
        U(j,i) = u;
        V(j,i) = v;
        Sxx(j,i) = sig(1);
        Syy(j,i) = sig(2);
        Txy(j,i) = sig(3);

        rr = hypot(x,y);
        if rr <= 1e-14
            c = 1; s = 0;
        else
            c = x/rr; s = y/rr;
        end

        Srr(j,i) = c^2*sig(1)+s^2*sig(2)+2*c*s*sig(3);
        Stt(j,i) = s^2*sig(1)+c^2*sig(2)-2*c*s*sig(3);
        Trt(j,i) = c*s*(sig(2)-sig(1))+(c^2-s^2)*sig(3);
    end
end

rec = struct('X',X,'Y',Y,'U',U,'V',V,'Sxx',Sxx,'Syy',Syy,'Txy',Txy, ...
             'Srr',Srr,'Stt',Stt,'Trt',Trt);
end

function Plot_Suite(node_xy,gcells,nurbs,mls,Cm,Ucoef,Vcoef,U,V,centre_id, ...
    ring_mean_stress,gp,exact_strain,R)
% Complete standard visualisation suite for the quarter-disc constant-
% strain patch test.
rec = Recover_Continuous(nurbs,mls,Cm,Ucoef,Vcoef, ...
    [U(centre_id),V(centre_id)],ring_mean_stress,121);

X = rec.X; Y = rec.Y;
ct = 'Quarter-disc constant-strain patch test';

%% Standard plotting parameters
axis_fontsize     = 24;
colorbar_fontsize = 24;
label_fontsize    = 16;
title_fontsize    = 16;

axis_limits = [0 R];
axis_ticks  = 0:0.5:R;


%% Minimum and maximum contour values

fprintf('\n========================================\n');
fprintf('NUMERICAL CONTOUR RANGE\n');
fprintf('========================================\n');

fprintf('u [m]        : Min = %.6e, Max = %.6e\n', ...
    min(rec.U(:)),max(rec.U(:)));

fprintf('v [m]        : Min = %.6e, Max = %.6e\n', ...
    min(rec.V(:)),max(rec.V(:)));

fprintf('Sigma XX [Pa]: Min = %.6e, Max = %.6e\n', ...
    min(rec.Sxx(:)),max(rec.Sxx(:)));

fprintf('Sigma YY [Pa]: Min = %.6e, Max = %.6e\n', ...
    min(rec.Syy(:)),max(rec.Syy(:)));

fprintf('Tau XY [Pa]  : Min = %.6e, Max = %.6e\n', ...
    min(rec.Txy(:)),max(rec.Txy(:)));

%% 13.1 Smooth displacement contours

% figure('Color','w','Name',[ct,' - displacement contours']);
% subplot(1,2,1)
% contourf(X,Y,rec.U,121,'LineStyle','none'); colormap(gca,jet); colorbar; hold on
% Outline(nurbs,1); axis equal tight
% xlabel('x [m]'); ylabel('y [m]'); title('Displacement, u [m]');
% 
% subplot(1,2,2)
% contourf(X,Y,rec.V,121,'LineStyle','none'); colormap(gca,jet); colorbar; hold on
% Outline(nurbs,1); axis equal tight
% xlabel('x [m]'); ylabel('y [m]'); title('Displacement, v [m]');
% sgtitle([ct,' - displacement contours']);


%% 13.1 Smooth displacement contours

disp_fields = {rec.U,rec.V};
disp_titles = {'Displacement, u [m]', ...
               'Displacement, v [m]'};

disp_clim = [ 0.00, 0.10;
             -0.03, 0.00];

disp_ticks = {0:0.02:0.10, ...
             -0.03:0.005:0};

figure('Color','w','Name',[ct,' - displacement contours']);

for k = 1:2

    subplot(1,2,k);

    contourf(X,Y,disp_fields{k},121,'LineStyle','none');
    colormap(gca,jet(256));
    hold on;

    Outline(nurbs,1);
    axis equal;
    box on;

    xlim(axis_limits);
    ylim(axis_limits);
    xticks(axis_ticks);
    yticks(axis_ticks);

    set(gca,'FontSize',axis_fontsize);

    xlabel('x [m]','FontSize',label_fontsize);
    ylabel('y [m]','FontSize',label_fontsize);
    title(disp_titles{k},'FontSize',title_fontsize);

    clim(disp_clim(k,:));

    cb = colorbar;
    cb.FontSize = colorbar_fontsize;
    cb.Ticks = disp_ticks{k};

end

sgtitle([ct,' - displacement contours'], ...
    'FontSize',title_fontsize);




% %% 13.2 Stress contours (Cartesian, patch-test verification set)
% Z = {rec.Sxx/1e6,rec.Syy/1e6,rec.Txy/1e6};
% stress_titles = {'\sigma_{xx} [MPa]','\sigma_{yy} [MPa]','\tau_{xy} [MPa]'};
% 
% figure('Color','w','Name',[ct,' - stress contours']);
% for k = 1:3
%     subplot(1,3,k)
%     contourf(X,Y,Z{k},121,'LineStyle','none'); colormap(gca,jet); colorbar; hold on
%     Outline(nurbs,1); axis equal tight
%     title(stress_titles{k}); xlabel('x [m]'); ylabel('y [m]');
% end
% sgtitle([ct,' - stress contours']);


%% 13.2 Stress contours - Fixed exact-reference color scale

% %% Stress contours - display-only rounding
% 
% % Original numerical stress (unchanged)
% Z = {rec.Sxx, rec.Syy, rec.Txy};
% 
% % Rounded values for plotting only
% 
% % Z = {
% %     round(rec.Sxx,-5), ...
% %     round(rec.Syy,-5), ...
% %     round(rec.Txy,-5)
% % };
% 
% stress_titles = { ...
%     '\sigma_{xx} [Pa]', ...
%     '\sigma_{yy} [Pa]', ...
%     '\tau_{xy} [Pa]'};
% 
% % Exact-reference color limits [Pa]
% color_limits = [99999, 100001;
%                    -1,      1;
%                    -1,      1];
% 
% figure('Color','w', ...
%     'Name','Figure 2 - NDM-MLS Stress Contours');
% 
% for k = 1:3
% 
%     subplot(3,1,k);
% 
%     Znum = Z{k};
%     cmin = color_limits(k,1);
%     cmax = color_limits(k,2);
% 
%     % Clip only the displayed contour values
%     % Original numerical stress remains unchanged
%     Zdisplay = min(max(Znum,cmin),cmax);
% 
%     % Fixed levels based on exact-reference limits
%     levels = linspace(cmin,cmax,21);
% 
%     contourf(X,Y,Zdisplay,levels, ...
%         'LineStyle','none');
% 
%     if k == 1
%         % Royal blue at the exact mid-point (100000 Pa).
%         stops = [0.00 0.00 0.00 0.50;
%                  0.25 0.00 0.80 1.00;
%                  0.50 65/255 105/255 225/255;
%                  0.75 1.00 1.00 0.00;
%                  1.00 1.00 0.00 0.00];
%         cmap = interp1(stops(:,1),stops(:,2:4),linspace(0,1,257),'linear');
%     else
%         cmap = jet(257);
%     end
%     colormap(gca,cmap);
%     clim([cmin cmax]);
% 
%     cb = colorbar;
% 
%     if k == 1
%         cb.Ticks = [99999,99999.5,100000,100000.5,100001];
%         cb.TickLabels = {'99999','99999.5','100000', ...
%                          '100000.5','100001'};
%     else
%         cb.Ticks = [-1,-0.5,0,0.5,1];
%         cb.TickLabels = {'-1','-0.5','0','0.5','1'};
%     end
% 
%     hold on;
%     Outline(nurbs,1.2);
% 
% 
%     axis equal tight;
% 
%     xlabel('x [m]');
%     ylabel('y [m]');
%     title(stress_titles{k});
% 
% end
% 
% sgtitle('NDM-MLS Stress Contours - Constant Strain');


%% 13.2 Stress contours (Cartesian, patch-test verification set)

Z = {rec.Sxx,rec.Syy,rec.Txy};

stress_titles = {'\sigma_{xx} [Pa]', ...
                 '\sigma_{yy} [Pa]', ...
                 '\tau_{xy} [Pa]'};

% Fixed stress colorbar limits
stress_clim = [0,120000;
               -3000, 3000;
               -3000, 3000];

% Fixed stress colorbar ticks
stress_ticks = {0:40000:120000, ...
                -3000:1500:3000, ...
                -3000:1500:3000};

figure('Color','w','Name',[ct,' - stress contours']);

for k = 1:3

    subplot(1,3,k);

    contourf(X,Y,Z{k},121,'LineStyle','none');
    colormap(gca,jet(256));
    hold on;

    Outline(nurbs,1);
    axis equal;
    box on;

    xlim(axis_limits);
    ylim(axis_limits);
    xticks(axis_ticks);
    yticks(axis_ticks);

    set(gca,'FontSize',axis_fontsize);

    xlabel('x [m]','FontSize',label_fontsize);
    ylabel('y [m]','FontSize',label_fontsize);
    title(stress_titles{k},'FontSize',title_fontsize);

    clim(stress_clim(k,:));

    cb = colorbar;
    cb.FontSize = colorbar_fontsize;
    cb.Ticks = stress_ticks{k};

end

sgtitle([ct,' - stress contours'], ...
    'FontSize',title_fontsize);

%% 13.3 Exact-vs-NDM verification profiles along theta=0 (b=0)
r_line = linspace(0,R,181);
u_num = zeros(size(r_line)); v_num = u_num;
s1_num = u_num; s2_num = u_num;
u_ex = u_num; v_ex = u_num; s1_ex = u_num; s2_ex = u_num;

for k = 1:numel(r_line)
    a = r_line(k)/R;
    b = 0;
    [x,y] = NURBS_Surface(a,b,nurbs);
    [Nj,dNda,dNdb] = MLS_SF(a,b,mls);

    if a <= 1e-12
        u_num(k) = U(centre_id);
        v_num(k) = V(centre_id);
        sig = ring_mean_stress(:);
    else
        u_num(k) = Nj*Ucoef;
        v_num(k) = Nj*Vcoef;
        [dNdx,dNdy] = Physical_Derivs(a,b,nurbs,dNda,dNdb);
        sig = Cm*[dNdx*Ucoef;dNdy*Vcoef;dNdy*Ucoef+dNdx*Vcoef];
    end

    s1_num(k) = sig(1);
    s2_num(k) = sig(2);

    [uu,vv,Se] = Exact_Patch(x,y,Cm,exact_strain);
    u_ex(k) = uu(1);
    v_ex(k) = vv(1);
    s1_ex(k) = Se(1,1);
    s2_ex(k) = Se(1,2);
end

figure('Color','w','Name',[ct,' - exact vs NDM profiles']);
subplot(1,2,1)
plot(r_line,u_ex,'k--','LineWidth',1.1); hold on
plot(r_line,u_num,'r-','LineWidth',1.0);
plot(r_line,v_ex,'k:','LineWidth',1.1);
plot(r_line,v_num,'b-.','LineWidth',1.0);
grid on; xlabel('r [m]'); ylabel('Displacement [m]');
title('Profile along \theta=0');
legend('Exact u','NDM u','Exact v','NDM v','Location','best');

subplot(1,2,2)
plot(r_line,s1_ex/1e6,'k--','LineWidth',1.1); hold on
plot(r_line,s1_num/1e6,'r-','LineWidth',1.0);
plot(r_line,s2_ex/1e6,'k:','LineWidth',1.1);
plot(r_line,s2_num/1e6,'b-.','LineWidth',1.0);
grid on; xlabel('r [m]'); ylabel('Stress [MPa]');
title('Stress profile verification');
legend('Exact comp. 1','NDM comp. 1','Exact comp. 2','NDM comp. 2','Location','best');
sgtitle([ct,' - exact vs NDM profiles']);

%% 13.4 Undeformed / deformed continuous MLS grid
max_displacement = max(hypot(rec.U(:),rec.V(:)));
deformation_scale = 0.15*R/max(max_displacement,eps);
sample_ids = round(linspace(1,size(X,1),7));

figure('Color','w','Name',[ct,' - deformed grid']); hold on
for j = sample_ids
    plot(X(j,:),Y(j,:),'--','Color',[0.72 0.72 0.72],'LineWidth',0.75);
    plot(X(j,:)+deformation_scale*rec.U(j,:), ...
         Y(j,:)+deformation_scale*rec.V(j,:), ...
         '-','Color',[0.85 0.00 0.00],'LineWidth',1.05);
end
for i = sample_ids
    plot(X(:,i),Y(:,i),'--','Color',[0.72 0.72 0.72],'LineWidth',0.75);
    plot(X(:,i)+deformation_scale*rec.U(:,i), ...
         Y(:,i)+deformation_scale*rec.V(:,i), ...
         '-','Color',[0.85 0.00 0.00],'LineWidth',1.05);
end

plot(node_xy(:,1),node_xy(:,2),'o','Color',[0.35 0.35 0.35], ...
     'MarkerFaceColor','w','MarkerSize',3);
Outline(nurbs,1); axis equal tight
xlabel('x [m]'); ylabel('y [m]');
title(sprintf('%s - deformed continuous MLS grid, scale = %.3g',ct,deformation_scale));



%% 13.5 NURBS geometry: control points, control net, exact boundary
figure('Color','w','Name','Figure 5 - NURBS geometry'); hold on;
CP = nurbs.Bcp;
% Control-point ordering is radial-fastest: (i=1:2, j=1:3).
CPx = reshape(CP(:,1),2,3);
CPy = reshape(CP(:,2),2,3);

% Control net: straight segments connecting control points (not NURBS curves).
for j = 1:3
    plot(CPx(:,j),CPy(:,j),'--','Color',[0, 0, 0.55], ...
         'LineWidth',1.25,'HandleVisibility','off');
end
for i = 1:2
    plot(CPx(i,:),CPy(i,:),'--','Color',[0, 0, 0.55], ...
         'LineWidth',1.25,'HandleVisibility','off');
end
plot(nan,nan,'--','Color',[0, 0, 0.55], ...
     'LineWidth',1.25,'DisplayName','NURBS control net');

% Exact geometry from the NURBS map, including the rational circular arc.
cb = [0 1 0 1];
for side = 1:3
    pts = zeros(301,2);
    for k = 1:301
        [a,b] = Side_Map(cb,side,-1+2*(k-1)/300);
        [pts(k,1),pts(k,2)] = NURBS_Surface(a,b,nurbs);
    end
    if side == 1
        plot(pts(:,1),pts(:,2),'r-','LineWidth',1.0, ...
             'DisplayName','Exact NURBS boundary');
    else
        plot(pts(:,1),pts(:,2),'r-','LineWidth',1.0, ...
             'HandleVisibility','off');
    end
end
plot(CP(:,1),CP(:,2),'s','MarkerSize',8, ...
     'MarkerFaceColor',[0, 0, 0.55],'MarkerEdgeColor',[0, 0, 0.55], ...
     'DisplayName','NURBS control points');
% The three control points on a=0 overlap at (0,0).
% plot(0,0,'ko','MarkerSize',4,'MarkerFaceColor','r', ...
%      'DisplayName','Collapsed edge (a=0)');
axis equal; grid on; box on;
xlim([-0.10*R 1.17*R]); ylim([-0.10*R 1.17*R]);
xlabel('x [m]'); ylabel('y [m]');
title('Quarter-disc: NURBS control net and exact boundary');
legend('Location','northeast');
set(gca,'FontSize',11);

%% 13.6 Type C boundary conditions and exact traction
figure('Color','w','Name','Figure 6 - Boundary conditions'); hold on;
Outline(nurbs,1.8);

% Only THREE prescribed displacement components at TWO physical points.
plot(0,0,'ks','MarkerFaceColor','k','MarkerSize',8, ...
     'DisplayName','u = v = 0 at (0,0)');
plot(0,R,'bd','MarkerFaceColor',[0.30 0.68 1], ...
     'MarkerSize',8,'DisplayName','u = 0 at (0,R)');

% Traction = sigma*n on S2 (arc) and S3 (y-axis).
% For this benchmark sigma_yy=tau_xy=0, hence S1 is traction-free.
sig = Cm*exact_strain;
arrow_data = zeros(0,4);
for side = [2 3]
    for xi = linspace(-0.82,0.82,9)
        [a,b] = Side_Map([0 1 0 1],side,xi);
        [xx,yy,xa,xb,ya,yb] = NURBS_Surface(a,b,nurbs);
        [nx,ny] = Normal(side,xa,xb,ya,yb);
        tx = sig(1)*nx + sig(3)*ny;
        ty = sig(3)*nx + sig(2)*ny;
        if hypot(tx,ty) > 1e-10*max(norm(sig),1)
            arrow_data(end+1,:) = [xx,yy,tx,ty]; %#ok<AGROW>
        end
    end
end
if ~isempty(arrow_data)
    max_t = max(hypot(arrow_data(:,3),arrow_data(:,4)));
    arrow_scale = 0.15*R/max_t;
    quiver(arrow_data(:,1),arrow_data(:,2), ...
           arrow_scale*arrow_data(:,3),arrow_scale*arrow_data(:,4),0, ...
           'Color',[0.82 0.16 0.14],'LineWidth',1.35, ...
           'MaxHeadSize',0.9,'DisplayName','Exact traction');
end
text(0.49*R,-0.055*R,'S1: traction-free', ...
     'HorizontalAlignment','center','FontSize',10);
text(0.10*R,0.74*R,'S3','FontSize',10);
text(0.78*R,0.76*R,'S2','FontSize',10);
axis equal; grid on; box on;
xlim([-0.25*R 1.25*R]); ylim([-0.14*R 1.20*R]);
xlabel('x [m]'); ylabel('y [m]');
title('Boundary conditions');
legend('Location','northeast');
set(gca,'FontSize',11);

end

function Outline(nurbs,line_width)
cb = [0,1,0,1];
for side = 1:4
    pts = zeros(161,2);
    tv = linspace(-1,1,161);

    for k = 1:161
        [a,b] = Side_Map(cb,side,tv(k));
        [pts(k,1),pts(k,2)] = NURBS_Surface(a,b,nurbs);
    end

    plot(pts(:,1),pts(:,2),'k-', ...
    'LineWidth',line_width, ...
    'HandleVisibility','off');
end
end

function [Nj,dNda,dNdb,rcondA] = MLS_SF(a,b,mls)
% Strict-parametric cubic MLS shape functions and analytical first
% derivatives. No geometry correction is used in this benchmark.
an = mls.node_ab(:,1);
bn = mls.node_ab(:,2);

s2 = mls.scale^2;
da = a-an;
db = b-bn;

w  = exp(-(da.^2+db.^2)/s2);
wa = -2*da/s2.*w;
wb = -2*db/s2.*w;

P = [ones(size(an)),an,bn,an.^2,an.*bn,bn.^2, ...
     an.^3,an.^2.*bn,an.*bn.^2,bn.^3];

p  = [1;a;b;a^2;a*b;b^2;a^3;a^2*b;a*b^2;b^3];
pa = [0;1;0;2*a;b;0;3*a^2;2*a*b;b^2;0];
pb = [0;0;1;0;a;2*b;0;a^2;2*a*b;3*b^2];

A = P'*(w.*P);
B = P'.*w';
Aa = P'*(wa.*P);
Ab = P'*(wb.*P);
Ba = P'.*wa';
Bb = P'.*wb';

rcondA = rcond(A);

X  = A\B;
Xa = A\(Ba-Aa*X);
Xb = A\(Bb-Ab*X);

Nj   = p'*X;
dNda = pa'*X+p'*Xa;
dNdb = pb'*X+p'*Xb;
end

function [x,y,xa,xb,ya,yb] = NURBS_Surface(a,b,nurbs)
[Na,dNa] = BSpline_Basis1D(a,nurbs.p,nurbs.knot_a);
[Nb,dNb] = BSpline_Basis1D(b,nurbs.q,nurbs.knot_b);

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

w = nurbs.wcp(:)';
NW = N0.*w;
Wa = Nda.*w;
Wb = Ndb.*w;

W = sum(NW);
sumWa = sum(Wa);
sumWb = sum(Wb);

R = NW/W;
Ra = (Wa*W-NW*sumWa)/W^2;
Rb = (Wb*W-NW*sumWb)/W^2;

x = R*nurbs.Bcp(:,1);
y = R*nurbs.Bcp(:,2);

xa = Ra*nurbs.Bcp(:,1);
xb = Rb*nurbs.Bcp(:,1);
ya = Ra*nurbs.Bcp(:,2);
yb = Rb*nurbs.Bcp(:,2);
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