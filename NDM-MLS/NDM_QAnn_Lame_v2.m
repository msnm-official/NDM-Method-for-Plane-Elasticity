% ========================================================================
% File    : NDMMLS_PS_QuarterAnnulus_LameCylinder_v2.m
% Project : NDM 2.0 - 2D Plane-Stress Standalone Benchmarks
% Case    : Quarter-Annulus / Lame Thick-Walled Cylinder Benchmark
%
% Method  : NURBS-Divergence-Meshless (NDM) Method
% Geometry: Exact NURBS mapping (quarter annulus, curved)
% Field   : Moving Least Squares (MLS) approximation, cubic basis,
%           strict-parametric formulation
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
%
% Formulation (strict-parametric baseline):
%   - Unlike the curved constant-strain / pure-shear patch tests in this
%     family (which use a geometry-pulled cubic basis), the Lame
%     benchmark keeps the verified STRICT-PARAMETRIC cubic MLS basis: the
%     polynomial basis is built directly from the parametric coordinates
%     (a,b), matching the original Python v2 reference baseline.
%   - The MLS support/weight metric (Gaussian weight, moment matrix A)
%     uses Euclidean distance in parametric (a,b) space, as in all other
%     benchmarks in this family.
%   - The NDM C-D-A-B-K construction remains explicit in MAIN, unchanged
%     from the other quarter-annulus benchmarks.
%
% Reference (Python v2, source script
% NDM_PS_QuarterAnnulus_LameCylinder_v2p0_standard.py):
%   relative L2 u       : 4.626e-05
%   relative L2 v       : 4.626e-05
%   relative L2 stress  : 4.602e-04
%   algebraic residual  : 9.264e-15
%   note                : strict-parametric Lame baseline
% ========================================================================

clc; clear; close all;

%% ========================================================================
%  1. MATERIAL, GEOMETRY AND PRESSURE DATA
% ========================================================================
E  = 210e9;
nu = 0.30;
t  = 0.01;

Cm = (E/(1-nu^2))*[1,nu,0;
                   nu,1,0;
                   0,0,(1-nu)/2];

ri = 1.0;
ro = 2.0;

p_i = 1.0e6;                    % Internal pressure [Pa]
p_o = 0.0;                      % External pressure [Pa]

basis_mode = 'strict_parametric';

%% ========================================================================
%  2. EXACT QUARTER-ANNULUS NURBS GEOMETRY
%  a-direction: radial, b-direction: circumferential
%
%  S1: bottom edge   (b = b_min, x-axis radial edge) -> symmetry, v=0
%  S2: outer arc     (a = a_max)                     -> external pressure
%  S3: y-axis edge   (b = b_max)                      -> symmetry, u=0
%  S4: inner arc     (a = a_min)                      -> internal pressure
% ========================================================================
p = 1;
q = 2;

knot_a = [0 0 1 1];
knot_b = [0 0 0 1 1 1];

Bcp = [ri,0;
       ro,0;
       ri,ri;
       ro,ro;
       0,ri;
       0,ro];

wcp = [1;
       1;
       1/sqrt(2);
       1/sqrt(2);
       1;
       1];

nurbs.p = p;
nurbs.q = q;
nurbs.knot_a = knot_a;
nurbs.knot_b = knot_b;
nurbs.Bcp = Bcp;
nurbs.wcp = wcp;

%% ========================================================================
%  3. NDM DISCRETISATION
% ========================================================================
mx = 10;                        % 11 field nodes in a(radial)-direction
my = 10;                        % 11 field nodes in b(circumferential)-direction
ng = 8;                         % Gauss points per cell side

nplot_a = 121;
nplot_b = 121;

[node_ab,node_xy] = Create_FieldNodes(mx,my,nurbs);
nnode = size(node_ab,1);

cell_bounds = Create_IntegrationCells(mx,my,nurbs);
[gp,gw] = NDM_Gauss(ng);

%% ========================================================================
%  4. MLS FIELD DEFINITION (STRICT-PARAMETRIC CUBIC BASIS)
%  Physical nodal coordinates node_xy are still stored in mls (used by the
%  MLS reproduction audit), but the polynomial basis itself is built
%  purely from parametric (a,b), matching the Python v2 reference.
% ========================================================================
mls.degree     = 3;
mls.scale      = 0.30;          % Stable full-rank baseline in unit parametric domain
mls.node_ab    = node_ab;
mls.node_xy    = node_xy;
mls.basis_mode = basis_mode;

[a_range,b_range] = NURBS_ParametricBounds(nurbs);
tol_boundary = 1e-12;

%% ========================================================================
%  5. EXACT LAME SOLUTION AT FIELD NODES
% ========================================================================
[u_node_exact,v_node_exact,stress_exact] = ...
    Exact_Lame(node_xy(:,1),node_xy(:,2),E,nu,ri,ro,p_i,p_o);

%% ========================================================================
%  6. VERIFICATION PRE-CHECKS
%  MLS reproduction audit (partition of unity, coordinate reproduction,
%  derivative identities) and exact-geometry audit (integrated quarter-
%  annulus area, inner/outer radius reproduction).
% ========================================================================
sf_audit = SF_Audit(mls,nurbs,15);

[area_exact,area_nurbs,area_rel_error,err_ri,err_ro,min_geom_detJ] = ...
    Geometry_Audit(nurbs,cell_bounds,gp,gw,ri,ro);

%% ========================================================================
%  7. NDM GLOBAL MATRIX K
%  All four sides carry a boundary condition: bottom and y-axis are
%  essential symmetry edges (Section 9); outer and inner arcs carry the
%  natural radial pressure (Section 8). All four are therefore excluded
%  from the interior K assembly here.
% ========================================================================
K = zeros(2*nnode,2*nnode);
min_rcondA = sf_audit.min_rcondA;
min_detJ = inf;

k0 = E/(1-nu^2);
k1 = (1-nu)/2;
side_sign = [+1,+1,-1,-1];

for i = 1:nnode
    cb = cell_bounds(i,:);
    rows_i = [i,nnode+i];

    for side = 1:4
        on_bottom = (side==1) && abs(cb(3)-b_range(1)) < tol_boundary;
        on_outer  = (side==2) && abs(cb(2)-a_range(2)) < tol_boundary;
        on_yaxis  = (side==3) && abs(cb(4)-b_range(2)) < tol_boundary;
        on_inner  = (side==4) && abs(cb(1)-a_range(1)) < tol_boundary;

        if on_bottom || on_outer || on_yaxis || on_inner
            continue
        end

        for ig = 1:ng
            [a,b,Jsn] = Cell_SideMapping(cb,side,gp(ig));
            [~,~,dxda,dxdb,dyda,dydb] = NURBS_Surface(a,b,nurbs);

            detJ = dxda*dydb-dxdb*dyda;
            min_detJ = min(min_detJ,detJ);
            if detJ <= 0
                error('Non-positive NURBS Jacobian detected: detJ = %.3e',detJ);
            end

            [~,dNda,dNdb,rcondA] = MLS_SF(a,b,mls,nurbs);
            min_rcondA = min(min_rcondA,rcondA);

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

%% ========================================================================
%  8. NATURAL BOUNDARY VECTOR F
%  S4 (inner arc): internal pressure p_i. S2 (outer arc): external
%  pressure p_o. Symmetry edges (S1, S3) are traction-free and are
%  handled purely through the essential BC of Section 9.
% ========================================================================
Fx = zeros(nnode,1);
Fy = zeros(nnode,1);
applied_resultant = zeros(2,1);

for i = 1:nnode
    cb = cell_bounds(i,:);

    for side = [2,4]
        is_outer = (side==2) && abs(cb(2)-a_range(2)) < tol_boundary;
        is_inner = (side==4) && abs(cb(1)-a_range(1)) < tol_boundary;

        if ~(is_outer || is_inner)
            continue
        end

        pval = p_o;
        if is_inner
            pval = p_i;
        end

        for ig = 1:ng
            [a,b,Jsn] = Cell_SideMapping(cb,side,gp(ig));
            [~,~,dxda,dxdb,dyda,dydb] = NURBS_Surface(a,b,nurbs);
            [nx,ny] = Boundary_UnitNormal(side,dxda,dxdb,dyda,dydb);

            % Pressure traction: t_bar = -p*n
            dsdp = Side_PhysicalMetric(side,dxda,dxdb,dyda,dydb);
            dF = t*(-pval)*[nx;ny]*dsdp*gw(ig)*Jsn;

            applied_resultant = applied_resultant+dF;
            Fx(i) = Fx(i)-dF(1);
            Fy(i) = Fy(i)-dF(2);
        end
    end
end

F = [Fx;Fy];

expected_resultant = [t*p_i*ri-t*p_o*ro; t*p_i*ri-t*p_o*ro];
resultant_rel_error = norm(applied_resultant-expected_resultant) / ...
                       max(norm(expected_resultant),eps);

%% ========================================================================
%  9. ESSENTIAL BOUNDARY CONDITIONS
%  S1 (bottom, b=b_min): v = 0.  S3 (y-axis, b=b_max): u = 0.
%  Symmetry conditions imposed through single-component MLS row
%  replacement.
% ========================================================================
bottom_nodes = find(abs(node_ab(:,2)-b_range(1)) < 1e-9);
yaxis_nodes  = find(abs(node_ab(:,2)-b_range(2)) < 1e-9);

Kbc = K;
Fbc = F;

for i = bottom_nodes(:)'
    [Nj,~,~,rcondA] = MLS_SF(node_ab(i,1),node_ab(i,2),mls,nurbs);
    min_rcondA = min(min_rcondA,rcondA);

    rowV = nnode+i;
    Kbc(rowV,:) = 0;
    Kbc(rowV,nnode+1:end) = Nj;
    Fbc(rowV) = 0;
end

for i = yaxis_nodes(:)'
    [Nj,~,~,rcondA] = MLS_SF(node_ab(i,1),node_ab(i,2),mls,nurbs);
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
% ========================================================================
[U,V,stress_node,min_rcondA] = Recover_NodalFields( ...
    node_ab,nurbs,mls,Cm,Ucoef,Vcoef,min_rcondA);

rel_L2_u = norm(U-u_node_exact)/max(norm(u_node_exact),eps);
rel_L2_v = norm(V-v_node_exact)/max(norm(v_node_exact),eps);
rel_L2_stress = norm(stress_node(:)-stress_exact(:))/max(norm(stress_exact(:)),eps);

max_abs_u = max(abs(U-u_node_exact));
max_abs_v = max(abs(V-v_node_exact));
max_abs_stress = max(abs(stress_node(:)-stress_exact(:)));

% Polar stress components for Lame benchmark verification
stress_polar_node = Polar_Stress(stress_node,node_xy);
stress_polar_exact = Polar_Stress(stress_exact,node_xy);

rel_L2_sr = norm(stress_polar_node(:,1)-stress_polar_exact(:,1)) / ...
            norm(stress_polar_exact(:,1));
rel_L2_st = norm(stress_polar_node(:,2)-stress_polar_exact(:,2)) / ...
            norm(stress_polar_exact(:,2));
max_abs_trt = max(abs(stress_polar_node(:,3)));

%% ========================================================================
%  12. CONTINUOUS FIELD RECOVERY
% ========================================================================
[X_plot,Y_plot,U_plot,V_plot,Sxx_plot,Syy_plot,Txy_plot] = ...
    Continuous_Recovery(nurbs,mls,Cm,Ucoef,Vcoef,nplot_a,nplot_b);

%% ========================================================================
%  13. RESULTS SUMMARY
% ========================================================================
fprintf('\n============================================================\n');
fprintf(' NDM-MLS PLANE-STRESS: QUARTER-ANNULUS LAME THICK-CYLINDER BENCHMARK\n');
fprintf('============================================================\n');
fprintf('Inner / outer radius [m]        : %.3f / %.3f\n',ri,ro);
fprintf('Internal / external p [Pa]      : %.3e / %.3e\n',p_i,p_o);
fprintf('NURBS degree (p,q)              : (%d,%d)\n',p,q);
fprintf('NURBS control points            : %d\n',size(Bcp,1));
fprintf('Field nodes                     : %d x %d = %d\n',mx+1,my+1,nnode);
fprintf('Degrees of freedom               : %d\n',2*nnode);
fprintf('Integration cells               : %d\n',size(cell_bounds,1));
fprintf('Gauss points per cell side      : %d\n',ng);
fprintf('MLS basis mode                  : %s\n',mls.basis_mode);
fprintf('MLS polynomial degree / scale   : %d / %.3f\n',mls.degree,mls.scale);
fprintf('MLS support / weight            : global / parametric Gaussian\n');
fprintf('Fine plotting grid              : %d x %d\n',nplot_a,nplot_b);
fprintf('Minimum MLS rcond(A)            : %.3e\n',min_rcondA);
fprintf('Minimum NURBS det(J)            : %.3e\n',min_detJ);
fprintf('rcond(Ksolve)                   : %.3e\n',rcondKsolve);
fprintf('rank(Ksolve), tol 1e-12/1e-14  : %d / %d of %d\n', ...
        rank_tol12,rank_tol14,2*nnode);
fprintf('Relative algebraic residual     : %.3e\n\n',algebraic_residual);

fprintf('Exact-geometry verification\n');
fprintf('  Exact quarter-annulus area    : %.12e m^2\n',area_exact);
fprintf('  Integrated NURBS area         : %.12e m^2\n',area_nurbs);
fprintf('  Relative area error           : %.3e\n',area_rel_error);
fprintf('  Maximum inner-radius error    : %.3e m\n',err_ri);
fprintf('  Maximum outer-radius error    : %.3e m\n',err_ro);
fprintf('  Minimum geometry det(J)       : %.3e\n\n',min_geom_detJ);

fprintf('MLS reproduction audit\n');
fprintf('  Maximum partition error       : %.3e\n',sf_audit.max_partition_error);
fprintf('  Maximum a/b reproduction err  : %.3e\n',sf_audit.max_coordinate_error);
fprintf('  Maximum x/y reproduction err  : %.3e m\n',sf_audit.max_xy_reproduction_error);
fprintf('  Maximum derivative audit err  : %.3e\n\n',sf_audit.max_derivative_error);

fprintf('Boundary-load verification\n');
fprintf('  Applied resultant Fx          : %.6e N\n',applied_resultant(1));
fprintf('  Applied resultant Fy          : %.6e N\n',applied_resultant(2));
fprintf('  Expected resultant Fx         : %.6e N\n',expected_resultant(1));
fprintf('  Expected resultant Fy         : %.6e N\n',expected_resultant(2));
fprintf('  Relative resultant error      : %.3e\n\n',resultant_rel_error);

fprintf('Lame benchmark errors\n');
fprintf('  Relative L2 error in u        : %.3e\n',rel_L2_u);
fprintf('  Relative L2 error in v        : %.3e\n',rel_L2_v);
fprintf('  Maximum |u-u_exact|           : %.3e m\n',max_abs_u);
fprintf('  Maximum |v-v_exact|           : %.3e m\n',max_abs_v);
fprintf('  Relative L2 stress error      : %.3e\n',rel_L2_stress);
fprintf('  Maximum absolute stress error : %.3e Pa\n',max_abs_stress);
fprintf('  Relative L2 error sigma_rr    : %.3e\n',rel_L2_sr);
fprintf('  Relative L2 error sigma_tt    : %.3e\n',rel_L2_st);
fprintf('  Maximum |tau_rt|              : %.3e Pa\n\n',max_abs_trt);

fprintf('STATUS: LAME BENCHMARK SOLVED; use refinement for convergence assessment.\n');

%% ========================================================================
%  14. VISUALISATION
% ========================================================================
%  Plotting uses continuous MLS recovery and exact NURBS geometry.
outline_color = [0.20 0.20 0.20];

%% 14.1 Displacement contours
figure('Color','w','Name','NDM quarter-annulus displacement contours');
subplot(1,2,1)
contourf(X_plot,Y_plot,U_plot,121,'LineStyle','none'); hold on
Plot_Boundary(nurbs,'k','-',0.9);
axis equal tight; box on; grid off
xlabel('x [m]'); ylabel('y [m]'); title('Displacement, u [m]');
colormap(gca,'jet'); colorbar

subplot(1,2,2)
contourf(X_plot,Y_plot,V_plot,121,'LineStyle','none'); hold on
Plot_Boundary(nurbs,'k','-',0.9);
axis equal tight; box on; grid off
xlabel('x [m]'); ylabel('y [m]'); title('Displacement, v [m]');
colormap(gca,'jet'); colorbar

%% 14.2 Cartesian stress contours
figure('Color','w','Name','NDM quarter-annulus stress contours');
stress_titles = {'\sigma_{xx} [MPa]','\sigma_{yy} [MPa]','\tau_{xy} [MPa]'};
stress_fine = {Sxx_plot/1e6,Syy_plot/1e6,Txy_plot/1e6};

for ks = 1:3
    subplot(1,3,ks)
    contourf(X_plot,Y_plot,stress_fine{ks},121,'LineStyle','none'); hold on
    Plot_Boundary(nurbs,'k','-',0.9);
    axis equal tight; box on; grid off
    xlabel('x [m]'); ylabel('y [m]'); title(stress_titles{ks});
    colormap(gca,'jet'); colorbar
end

%% 14.3 Integration background
figure('Color','w','Name','NDM quarter-annulus integration background'); hold on

for ic = 1:size(cell_bounds,1)
    cb = cell_bounds(ic,:);

    for side = 1:4
        Plot_CellSide(cb,side,nurbs,[0.45 0.45 0.45],'-',0.55,21);
    end

    for side = 1:4
        for ig = 1:numel(gp)
            [a,b,~] = Cell_SideMapping(cb,side,gp(ig));
            [x,y] = NURBS_Surface(a,b,nurbs);
            plot(x,y,'.k','MarkerSize',4);
        end
    end
end

plot(node_xy(:,1),node_xy(:,2),'ko','MarkerSize',3.5,'MarkerFaceColor','k');
Plot_Boundary(nurbs,'k','-',1.0);

axis equal tight; box on; grid off
xlabel('x [m]'); ylabel('y [m]');
title(sprintf('NDM integration background: %d cells, %d nodes', ...
      size(cell_bounds,1),nnode));

%% 14.4 Deformed MLS field
displacement_xy = [U,V];
maximum_displacement = max(hypot(displacement_xy(:,1),displacement_xy(:,2)));
deformation_scale = 0.15*(ro-ri)/max(maximum_displacement,eps);

figure('Color','w','Name','NDM quarter-annulus deformed field'); hold on

for a_val = unique(node_ab(:,1))'
    Plot_Deformed_Line(nurbs,mls,Ucoef,Vcoef,deformation_scale,a_val,true);
end
for b_val = unique(node_ab(:,2))'
    Plot_Deformed_Line(nurbs,mls,Ucoef,Vcoef,deformation_scale,b_val,false);
end

axis equal tight; box on; grid off
xlabel('x [m]'); ylabel('y [m]');
title(sprintf('Deformed MLS field, amplification = %.3g',deformation_scale));

%% 14.5 Lame radial-profile verification along theta = 0.5 (b=0.5)
r_line = linspace(ri,ro,150);
b_mid = 0.5;
sr_num_line = zeros(size(r_line));
st_num_line = zeros(size(r_line));
u_num_line = zeros(size(r_line));

for k = 1:numel(r_line)
    a_val = (r_line(k)-ri)/(ro-ri);

    [x,y,dxda,dxdb,dyda,dydb] = NURBS_Surface(a_val,b_mid,nurbs);
    [Nj,dNda,dNdb] = MLS_SF(a_val,b_mid,mls,nurbs);

    Jab = [dxda,dyda;dxdb,dydb];
    dNxy = Jab\[dNda;dNdb];
    dNdx = dNxy(1,:);
    dNdy = dNxy(2,:);

    sigma = Cm*[dNdx*Ucoef;dNdy*Vcoef;dNdy*Ucoef+dNdx*Vcoef];

    theta = atan2(y,x);
    c = cos(theta);
    s = sin(theta);

    sr_num_line(k) = c^2*sigma(1)+s^2*sigma(2)+2*c*s*sigma(3);
    st_num_line(k) = s^2*sigma(1)+c^2*sigma(2)-2*c*s*sigma(3);
    u_num_line(k)  = (Nj*Ucoef)*c+(Nj*Vcoef)*s;
end

A_lame = (p_i*ri^2-p_o*ro^2)/(ro^2-ri^2);
B_lame = ri^2*ro^2*(p_i-p_o)/(ro^2-ri^2);

sr_exact_line = A_lame-B_lame./r_line.^2;
st_exact_line = A_lame+B_lame./r_line.^2;
u_exact_line = ((1-nu)*A_lame*r_line+(1+nu)*B_lame./r_line)/E;

figure('Color','w','Name','Lame radial-profile verification');

subplot(1,3,1)
plot(r_line,sr_num_line,'LineWidth',1.1); hold on
plot(r_line,sr_exact_line,'--','LineWidth',1.1);
grid on; box on
xlabel('r [m]'); ylabel('Pa'); title('\sigma_{rr}');
legend('NDM-MLS','Exact','Location','best');

subplot(1,3,2)
plot(r_line,st_num_line,'LineWidth',1.1); hold on
plot(r_line,st_exact_line,'--','LineWidth',1.1);
grid on; box on
xlabel('r [m]'); ylabel('Pa'); title('\sigma_{\theta\theta}');
legend('NDM-MLS','Exact','Location','best');

subplot(1,3,3)
plot(r_line,u_num_line,'LineWidth',1.1); hold on
plot(r_line,u_exact_line,'--','LineWidth',1.1);
grid on; box on
xlabel('r [m]'); ylabel('m'); title('Radial displacement');
legend('NDM-MLS','Exact','Location','best');


%% ========================================================================
%  LOCAL FUNCTIONS
% ========================================================================

function [u,v,S] = Exact_Lame(x,y,E,nu,ri,ro,p_i,p_o)
% Lame solution for a thick cylinder in plane stress.
r = hypot(x,y);
c = x./r;
s = y./r;

A = (p_i*ri^2-p_o*ro^2)/(ro^2-ri^2);
B = ri^2*ro^2*(p_i-p_o)/(ro^2-ri^2);

sigma_r = A-B./r.^2;
sigma_t = A+B./r.^2;

u_r = ((1-nu)*A.*r+(1+nu)*B./r)/E;

u = u_r.*c;
v = u_r.*s;

sxx = sigma_r.*c.^2+sigma_t.*s.^2;
syy = sigma_r.*s.^2+sigma_t.*c.^2;
txy = (sigma_r-sigma_t).*s.*c;

S = [sxx,syy,txy];
end

function P = Polar_Stress(S,xy)
% Transform [sigma_xx,sigma_yy,tau_xy] to [sigma_rr,sigma_tt,tau_rt].
r = hypot(xy(:,1),xy(:,2));
c = xy(:,1)./r;
s = xy(:,2)./r;

P = [c.^2.*S(:,1)+s.^2.*S(:,2)+2*c.*s.*S(:,3), ...
     s.^2.*S(:,1)+c.^2.*S(:,2)-2*c.*s.*S(:,3), ...
     c.*s.*(S(:,2)-S(:,1))+(c.^2-s.^2).*S(:,3)];
end

function [node_ab,node_xy] = Create_FieldNodes(mx,my,nurbs)
[a_range,b_range] = NURBS_ParametricBounds(nurbs);
[ag,bg] = meshgrid(linspace(a_range(1),a_range(2),mx+1), ...
                   linspace(b_range(1),b_range(2),my+1));

node_ab = sortrows([ag(:),bg(:)],[2 1]);
nnode = size(node_ab,1);
node_xy = zeros(nnode,2);

for i = 1:nnode
    [x,y] = NURBS_Surface(node_ab(i,1),node_ab(i,2),nurbs);
    node_xy(i,:) = [x,y];
end
end

function cell_bounds = Create_IntegrationCells(mx,my,nurbs)
[a_range,b_range] = NURBS_ParametricBounds(nurbs);
na = mx+1;
nb = my+1;

a_bounds = linspace(a_range(1),a_range(2),na+1);
b_bounds = linspace(b_range(1),b_range(2),nb+1);

cell_bounds = zeros(na*nb,4);
id = 0;

for ib = 1:nb
    for ia = 1:na
        id = id+1;
        cell_bounds(id,:) = [a_bounds(ia),a_bounds(ia+1), ...
                             b_bounds(ib),b_bounds(ib+1)];
    end
end
end

function [a,b,Jsn] = Cell_SideMapping(cb,side,xi)
a1 = cb(1); a2 = cb(2);
b1 = cb(3); b2 = cb(4);

switch side
    case 1      % S1: b=b_min, bottom (x-axis) radial edge
        a = 0.5*((a2-a1)*xi+a2+a1);
        b = b1;
        Jsn = 0.5*(a2-a1);

    case 2      % S2: a=a_max, outer circular arc
        a = a2;
        b = 0.5*((b2-b1)*xi+b2+b1);
        Jsn = 0.5*(b2-b1);

    case 3      % S3: b=b_max, y-axis radial edge
        a = 0.5*((a2-a1)*xi+a2+a1);
        b = b2;
        Jsn = 0.5*(a2-a1);

    case 4      % S4: a=a_min, inner circular arc
        a = a1;
        b = 0.5*((b2-b1)*xi+b2+b1);
        Jsn = 0.5*(b2-b1);

    otherwise
        error('Cell_SideMapping: side must be 1, 2, 3 or 4.');
end
end

function [nx,ny] = Boundary_UnitNormal(side,dxda,dxdb,dyda,dydb)
switch side
    case 1
        n = [dyda;-dxda];
    case 2
        n = [dydb;-dxdb];
    case 3
        n = [-dyda;dxda];
    case 4
        n = [-dydb;dxdb];
    otherwise
        error('Boundary_UnitNormal: side must be 1, 2, 3 or 4.');
end

nn = norm(n);
if nn <= eps
    error('Boundary_UnitNormal: degenerate boundary tangent detected.');
end

n = n/nn;
nx = n(1);
ny = n(2);
end

function dsdp = Side_PhysicalMetric(side,dxda,dxdb,dyda,dydb)
if side == 1 || side == 3
    dsdp = sqrt(dxda^2+dyda^2);
else
    dsdp = sqrt(dxdb^2+dydb^2);
end
end

function [Nj,dNda,dNdb,rcondA] = MLS_SF(a,b,mls,nurbs)
% MLS shape functions and analytical first derivatives. The weight
% function support metric is always parametric (a,b) Euclidean distance.
% The polynomial basis itself may be parametric or geometry-pulled,
% selected by mls.basis_mode. This Lame benchmark uses the
% strict-parametric branch.

an = mls.node_ab(:,1);
bn = mls.node_ab(:,2);

da = a-an;
db = b-bn;
s2 = mls.scale^2;

w  = exp(-(da.^2+db.^2)/s2);
wa = -2*da/s2.*w;
wb = -2*db/s2.*w;

if strcmp(mls.basis_mode,'geometry_pulled')
    [pnode,p,pa,pb] = Basis_GeometryPulled(a,b,mls,nurbs);
else
    [pnode,p,pa,pb] = Basis_Parametric(a,b,an,bn,mls.degree);
end

Amls  = pnode'*(w.*pnode);
Bmls  = pnode'.*w';
Amlsa = pnode'*(wa.*pnode);
Amlsb = pnode'*(wb.*pnode);
Bmlsa = pnode'.*wa';
Bmlsb = pnode'.*wb';

rcondA = rcond(Amls);
if rcondA < 1e-13
    error('MLS_SF: moment matrix nearly singular, rcond = %.3e.',rcondA);
end

X  = Amls\Bmls;
Xa = Amls\(Bmlsa-Amlsa*X);
Xb = Amls\(Bmlsb-Amlsb*X);

Nj   = p'*X;
dNda = pa'*X+p'*Xa;
dNdb = pb'*X+p'*Xb;
end

function [P,p,pa,pb] = Basis_Parametric(a,b,an,bn,degree)
% Cubic polynomial basis built directly from parametric coordinates.
if degree ~= 3
    error('Basis_Parametric: degree is locked to 3 for this benchmark.');
end

P = [ones(size(an)),an,bn,an.^2,an.*bn,bn.^2, ...
     an.^3,an.^2.*bn,an.*bn.^2,bn.^3];

p  = [1;a;b;a^2;a*b;b^2;a^3;a^2*b;a*b^2;b^3];
pa = [0;1;0;2*a;b;0;3*a^2;2*a*b;b^2;0];
pb = [0;0;1;0;a;2*b;0;a^2;2*a*b;3*b^2];
end

function [P,p,pa,pb] = Basis_GeometryPulled(a,b,mls,nurbs)
% Cubic polynomial basis built from physical nodal coordinates (x_n,y_n),
% with the evaluation point's basis pulled back through the NURBS
% Jacobian at (a,b) using the chain rule. Retained for compatibility with
% the shared MLS_SF interface, though not used in the Lame benchmark.
[x,y,dxda,dxdb,dyda,dydb] = NURBS_Surface(a,b,nurbs);

xn = mls.node_xy(:,1);
yn = mls.node_xy(:,2);

P = [ones(size(xn)),xn,yn,xn.^2,xn.*yn,yn.^2, ...
     xn.^3,xn.^2.*yn,xn.*yn.^2,yn.^3];

p  = [1;x;y;x^2;x*y;y^2;x^3;x^2*y;x*y^2;y^3];
px = [0;1;0;2*x;y;0;3*x^2;2*x*y;y^2;0];
py = [0;0;1;0;x;2*y;0;x^2;2*x*y;3*y^2];

pa = px*dxda+py*dyda;
pb = px*dxdb+py*dydb;
end

function [U,V,stress_node,min_rcondA] = Recover_NodalFields( ...
    node_ab,nurbs,mls,Cm,Ucoef,Vcoef,min_rcondA)

nnode = size(node_ab,1);
U = zeros(nnode,1);
V = zeros(nnode,1);
stress_node = zeros(nnode,3);

for i = 1:nnode
    a = node_ab(i,1);
    b = node_ab(i,2);

    [Nj,dNda,dNdb,rcondA] = MLS_SF(a,b,mls,nurbs);
    min_rcondA = min(min_rcondA,rcondA);

    [~,~,dxda,dxdb,dyda,dydb] = NURBS_Surface(a,b,nurbs);
    Jab = [dxda,dyda;dxdb,dydb];
    dNxy = Jab\[dNda;dNdb];

    dNdx = dNxy(1,:);
    dNdy = dNxy(2,:);

    U(i) = Nj*Ucoef;
    V(i) = Nj*Vcoef;

    dudx = dNdx*Ucoef;
    dudy = dNdy*Ucoef;
    dvdx = dNdx*Vcoef;
    dvdy = dNdy*Vcoef;

    strain = [dudx;dvdy;dudy+dvdx];
    stress_node(i,:) = (Cm*strain)';
end
end

function audit = SF_Audit(mls,nurbs,nq)
% MLS reproduction audit: partition of unity, parametric coordinate
% reproduction, physical coordinate reproduction and, for the
% geometry-pulled basis only, physical derivative identities.

[a_range,b_range] = NURBS_ParametricBounds(nurbs);

audit.max_partition_error = 0;
audit.max_coordinate_error = 0;
audit.max_xy_reproduction_error = 0;
audit.max_derivative_error = 0;
audit.min_rcondA = inf;

for b = linspace(b_range(1),b_range(2),nq)
    for a = linspace(a_range(1),a_range(2),nq)
        [Nj,dNda,dNdb,rcondA] = MLS_SF(a,b,mls,nurbs);
        [x,y,dxda,dxdb,dyda,dydb] = NURBS_Surface(a,b,nurbs);

        audit.min_rcondA = min(audit.min_rcondA,rcondA);
        audit.max_partition_error = max(audit.max_partition_error, ...
                                         abs(sum(Nj)-1));
        audit.max_coordinate_error = max(audit.max_coordinate_error,max([ ...
            abs(Nj*mls.node_ab(:,1)-a),abs(Nj*mls.node_ab(:,2)-b)]));
        audit.max_xy_reproduction_error = max(audit.max_xy_reproduction_error,max([ ...
            abs(Nj*mls.node_xy(:,1)-x),abs(Nj*mls.node_xy(:,2)-y)]));
        audit.max_derivative_error = max(audit.max_derivative_error,max([ ...
            abs(sum(dNda)),abs(sum(dNdb))]));

        if strcmp(mls.basis_mode,'geometry_pulled')
            audit.max_derivative_error = max(audit.max_derivative_error,max([ ...
                abs(dNda*mls.node_xy(:,1)-dxda), ...
                abs(dNdb*mls.node_xy(:,1)-dxdb), ...
                abs(dNda*mls.node_xy(:,2)-dyda), ...
                abs(dNdb*mls.node_xy(:,2)-dydb)]));
        end
    end
end
end

function [area_exact,area_nurbs,area_rel_error,err_ri,err_ro,min_geom_detJ] = ...
    Geometry_Audit(nurbs,cell_bounds,gp,gw,ri,ro)
% Exact-geometry audit: 2-D Gauss integration of the NURBS-mapped area
% against the exact quarter-annulus area, plus inner/outer radius
% reproduction sampled along the two circular arcs.

area_nurbs = 0;
min_geom_detJ = inf;

for ic = 1:size(cell_bounds,1)
    cb = cell_bounds(ic,:);
    Ja = 0.5*(cb(2)-cb(1));
    Jb = 0.5*(cb(4)-cb(3));

    for i = 1:numel(gp)
        a = 0.5*((cb(2)-cb(1))*gp(i)+cb(2)+cb(1));

        for j = 1:numel(gp)
            b = 0.5*((cb(4)-cb(3))*gp(j)+cb(4)+cb(3));

            [~,~,dxda,dxdb,dyda,dydb] = NURBS_Surface(a,b,nurbs);
            detJ = dxda*dydb-dxdb*dyda;
            min_geom_detJ = min(min_geom_detJ,detJ);

            area_nurbs = area_nurbs+detJ*gw(i)*gw(j)*Ja*Jb;
        end
    end
end

err_ri = 0;
err_ro = 0;

for b = linspace(0,1,201)
    [x_inner,y_inner] = NURBS_Surface(0,b,nurbs);
    [x_outer,y_outer] = NURBS_Surface(1,b,nurbs);

    err_ri = max(err_ri,abs(hypot(x_inner,y_inner)-ri));
    err_ro = max(err_ro,abs(hypot(x_outer,y_outer)-ro));
end

area_exact = 0.25*pi*(ro^2-ri^2);
area_rel_error = abs(area_nurbs-area_exact)/area_exact;
end

function [X,Y,U,V,Sxx,Syy,Txy] = Continuous_Recovery( ...
    nurbs,mls,Cm,Ucoef,Vcoef,nplot_a,nplot_b)

[a_range,b_range] = NURBS_ParametricBounds(nurbs);
a_values = linspace(a_range(1),a_range(2),nplot_a);
b_values = linspace(b_range(1),b_range(2),nplot_b);

X = zeros(nplot_b,nplot_a);
Y = zeros(nplot_b,nplot_a);
U = zeros(nplot_b,nplot_a);
V = zeros(nplot_b,nplot_a);
Sxx = zeros(nplot_b,nplot_a);
Syy = zeros(nplot_b,nplot_a);
Txy = zeros(nplot_b,nplot_a);

for ib = 1:nplot_b
    b = b_values(ib);

    for ia = 1:nplot_a
        a = a_values(ia);

        [x,y,dxda,dxdb,dyda,dydb] = NURBS_Surface(a,b,nurbs);
        [Nj,dNda,dNdb] = MLS_SF(a,b,mls,nurbs);

        Jab = [dxda,dyda;dxdb,dydb];
        dNxy = Jab\[dNda;dNdb];
        dNdx = dNxy(1,:);
        dNdy = dNxy(2,:);

        sigma = Cm*[dNdx*Ucoef;dNdy*Vcoef;dNdy*Ucoef+dNdx*Vcoef];

        X(ib,ia) = x;
        Y(ib,ia) = y;
        U(ib,ia) = Nj*Ucoef;
        V(ib,ia) = Nj*Vcoef;
        Sxx(ib,ia) = sigma(1);
        Syy(ib,ia) = sigma(2);
        Txy(ib,ia) = sigma(3);
    end
end
end

function Plot_Boundary(nurbs,color,line_style,line_width)
[a_range,b_range] = NURBS_ParametricBounds(nurbs);
cb = [a_range(1),a_range(2),b_range(1),b_range(2)];

for side = 1:4
    Plot_CellSide(cb,side,nurbs,color,line_style,line_width,161);
end
end

function Plot_CellSide(cb,side,nurbs,color,line_style,line_width,ns)
xy = zeros(ns,2);
xi_vec = linspace(-1,1,ns);

for k = 1:ns
    [a,b] = Cell_SideMapping(cb,side,xi_vec(k));
    [xy(k,1),xy(k,2)] = NURBS_Surface(a,b,nurbs);
end

plot(xy(:,1),xy(:,2),'Color',color,'LineStyle',line_style,'LineWidth',line_width);
end

function Plot_Deformed_Line(nurbs,mls,Ucoef,Vcoef,scale,value,is_a_constant)
ns = 101;
p0 = zeros(ns,2);
p1 = zeros(ns,2);
tt = linspace(0,1,ns);

for k = 1:ns
    if is_a_constant
        a = value;
        b = tt(k);
    else
        a = tt(k);
        b = value;
    end

    [x,y] = NURBS_Surface(a,b,nurbs);
    Nj = MLS_SF(a,b,mls,nurbs);
    u = Nj*Ucoef;
    v = Nj*Vcoef;

    p0(k,:) = [x,y];
    p1(k,:) = [x+scale*u,y+scale*v];
end

plot(p0(:,1),p0(:,2),'--','Color',[0.72 0.72 0.72],'LineWidth',0.65);
plot(p1(:,1),p1(:,2),'-','Color',[0.85 0.00 0.00],'LineWidth',1.00);
end

function [x,y,dxda,dxdb,dyda,dydb] = NURBS_Surface(a,b,nurbs)
p = nurbs.p; q = nurbs.q;
Ua = nurbs.knot_a;
Ub = nurbs.knot_b;
Bcp = nurbs.Bcp;
wcp = nurbs.wcp(:);

[Na,dNada] = BSpline_Basis1D(a,p,Ua);
[Nb,dNbdb] = BSpline_Basis1D(b,q,Ub);

nca = numel(Na);
ncb = numel(Nb);

N0 = zeros(1,nca*ncb);
dN0da = zeros(1,nca*ncb);
dN0db = zeros(1,nca*ncb);

id = 0;
for jb = 1:ncb
    for ia = 1:nca
        id = id+1;
        N0(id) = Na(ia)*Nb(jb);
        dN0da(id) = dNada(ia)*Nb(jb);
        dN0db(id) = Na(ia)*dNbdb(jb);
    end
end

NW = N0.*wcp';
dNWda = dN0da.*wcp';
dNWdb = dN0db.*wcp';

W = sum(NW);
dWda = sum(dNWda);
dWdb = sum(dNWdb);

R = NW/W;
dRda = (dNWda*W-NW*dWda)/W^2;
dRdb = (dNWdb*W-NW*dWdb)/W^2;

x = R*Bcp(:,1);
y = R*Bcp(:,2);

dxda = dRda*Bcp(:,1);
dxdb = dRdb*Bcp(:,1);
dyda = dRda*Bcp(:,2);
dydb = dRdb*Bcp(:,2);
end

function [N,dN] = BSpline_Basis1D(u,p,U)
N = BSpline_BasisDegree(u,p,U);

if p == 0
    dN = zeros(size(N));
    return
end

Nm1 = BSpline_BasisDegree(u,p-1,U);
nb = numel(N);
dN = zeros(1,nb);
tol = 100*eps(max(1,max(abs(U))));

for i = 1:nb
    den1 = U(i+p)-U(i);
    den2 = U(i+p+1)-U(i+1);

    if abs(den1) > tol
        dN(i) = dN(i)+p*Nm1(i)/den1;
    end
    if abs(den2) > tol
        dN(i) = dN(i)-p*Nm1(i+1)/den2;
    end
end
end

function N = BSpline_BasisDegree(u,p,U)
m = numel(U);
tol = 100*eps(max(1,max(abs(U))));
Nprev = zeros(1,m-1);

if abs(u-U(end)) <= tol
    id = find(U(2:end)-U(1:end-1)>tol,1,'last');
    if ~isempty(id)
        Nprev(id) = 1;
    end
else
    for i = 1:m-1
        if U(i) <= u && u < U(i+1)
            Nprev(i) = 1;
        end
    end
end

for k = 1:p
    ncur = m-k-1;
    Ncur = zeros(1,ncur);

    for i = 1:ncur
        den1 = U(i+k)-U(i);
        den2 = U(i+k+1)-U(i+1);

        if abs(den1) > tol
            Ncur(i) = Ncur(i)+(u-U(i))/den1*Nprev(i);
        end
        if abs(den2) > tol
            Ncur(i) = Ncur(i)+(U(i+k+1)-u)/den2*Nprev(i+1);
        end
    end

    Nprev = Ncur;
end

N = Nprev;
end

function [gp,gw] = NDM_Gauss(ng)
if ng == 1
    gp = 0;
    gw = 2;
    return
end

k = (1:ng-1)';
beta = k./sqrt(4*k.^2-1);
Jg = diag(beta,1)+diag(beta,-1);

[V,Dg] = eig(Jg);
[gp,id] = sort(diag(Dg));
V = V(:,id);
gw = 2*(V(1,:)'.^2);
end

function [a_range,b_range] = NURBS_ParametricBounds(nurbs)
a_range = [nurbs.knot_a(nurbs.p+1),nurbs.knot_a(end-nurbs.p)];
b_range = [nurbs.knot_b(nurbs.q+1),nurbs.knot_b(end-nurbs.q)];
end