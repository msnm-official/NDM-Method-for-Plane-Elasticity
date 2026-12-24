% ========================================================================
% File    : NDMMLS_QANNULUS_PS.m
% Project : NDM 2.0 - 2D Plane-Stress Standalone Benchmarks
% Case    : Quarter Annulus / Lamé Thick-Walled Cylinder Benchmark
% PAPER YE ET AL (2021)
%
% Method  : NURBS-Divergence-Meshless (NDM) Method
% Geometry: Exact NURBS mapping
% Field   : Moving Least Squares (MLS) approximation
%
% Coordinates:
%   Natural space      : (xi,eta)
%   NURBS parametric   : (a,b)
%   Physical space     : (x,y)
%
% Naming convention:
%   NDMMLS_PS_<Geometry>_<Case>.m
%
% Revision        : Parametric-native MLS repeat benchmark (20/08/2026)
%
% Locked formulation:
%   - MLS nodes, distance, support, polynomial basis and derivatives use
%     only NURBS parametric coordinates (a,b).
%   - Physical derivatives enter only through the NURBS Jacobian.
%   - The NDM C-D-A-B-K construction remains explicit in MAIN.
% ========================================================================

clc; clear; close all;

%% ========================================================================
%  1. MATERIAL, GEOMETRY AND PRESSURE
% ========================================================================
E  = 1e5;
nu = 0.3;
t  = 0.01;

Cm = (E/(1-nu^2))*[1,nu,0;
                   nu,1,0;
                   0,0,(1-nu)/2];

ri = 1.0;
ro = 2.0;

p_i = 1e3;                    % Internal pressure [Pa]
p_o = 0.0;                      % External pressure [Pa]

%% ========================================================================
%  2. EXACT QUARTER-ANNULUS NURBS GEOMETRY
%  a-direction: radial, b-direction: circumferential
%
%  S1: x-axis radial edge
%  S2: outer circular arc
%  S3: y-axis radial edge
%  S4: inner circular arc
% ========================================================================
p = 1;
q = 2;

knot_a = [0 0 1 1];
knot_b = [0 0 0 1 1 1];

% Tensor-product order: a-direction changes first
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
mx = 10;                        % 11 field nodes in radial direction
my = 10;                        % 11 field nodes in circumferential direction
ng = 8;                         % Gauss points per cell side

nplot_a = 101;
nplot_b = 101;

[node_ab,node_xy] = Create_FieldNodes(mx,my,nurbs);
nnode = size(node_ab,1);

cell_bounds = Create_IntegrationCells(mx,my,nurbs);
[gp,gw] = NDM_Gauss(ng);

%% ========================================================================
%  4. PARAMETRIC-NATIVE MLS FIELD APPROXIMATION
%  No physical nodal coordinates are stored in mls.
% ========================================================================
mls.degree  = 3;
mls.scale   = 0.30;             % Stable full-rank baseline in unit parametric domain
mls.node_ab = node_ab;

[a_range,b_range] = NURBS_ParametricBounds(nurbs);
tol_boundary = 1e-12;

%% ========================================================================
%  5. EXACT LAME SOLUTION AT FIELD NODES
% ========================================================================
[u_node_exact,v_node_exact,stress_exact] = ...
    Exact_ThickCylinder(node_xy(:,1),node_xy(:,2),E,nu,ri,ro,p_i,p_o);

%% ========================================================================
%  6. NDM GLOBAL MATRIX K
%  All external sides are BC sides, so their boundary terms are excluded.
% ========================================================================
tic_assembly = tic;
K = zeros(2*nnode,2*nnode);
min_rcondA = inf;
min_detJ = inf;

k0 = E/(1-nu^2);
k1 = (1-nu)/2;
side_sign = [+1,+1,-1,-1];

sf_audit = Audit_MLS_Parametric(mls,nurbs,node_xy,a_range,b_range,21);
min_rcondA = min(min_rcondA,sf_audit.min_rcondA);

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

            [~,dNda,dNdb,rcondA] = MLS_SF(a,b,mls);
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
%  7. NATURAL BOUNDARY VECTOR F
%  S4: internal pressure. S2 and symmetry tangential tractions are zero.
% ========================================================================
Fx = zeros(nnode,1);
Fy = zeros(nnode,1);
applied_resultant = zeros(2,1);

for i = 1:nnode
    cb = cell_bounds(i,:);

    if abs(cb(1)-a_range(1)) > tol_boundary
        continue
    end

    side = 4;                   % Inner circular arc

    for ig = 1:ng
        [a,b,Jsn] = Cell_SideMapping(cb,side,gp(ig));
        [~,~,dxda,dxdb,dyda,dydb] = NURBS_Surface(a,b,nurbs);
        [nx,ny] = Boundary_UnitNormal(side,dxda,dxdb,dyda,dydb);

        % Pressure traction: t_bar = -p*n
        tx = -p_i*nx;
        ty = -p_i*ny;

        dsdp = Side_PhysicalMetric(side,dxda,dxdb,dyda,dydb);
        dF = t*[tx;ty]*dsdp*gw(ig)*Jsn;

        applied_resultant = applied_resultant+dF;
        Fx(i) = Fx(i)-dF(1);
        Fy(i) = Fy(i)-dF(2);
    end
end

F = [Fx;Fy];

expected_resultant = t*p_i*ri*[1;1];
resultant_rel_error = norm(applied_resultant-expected_resultant) / ...
                       norm(expected_resultant);

%% ========================================================================
%  8. SYMMETRY ESSENTIAL BOUNDARY CONDITIONS
%  S1: v=0,  S3: u=0.
% ========================================================================
bottom_nodes = find(abs(node_ab(:,2)-b_range(1)) < 1e-9);
yaxis_nodes  = find(abs(node_ab(:,2)-b_range(2)) < 1e-9);

Kbc = K;
Fbc = F;

for i = bottom_nodes(:)'
    [Nj,~,~,rcondA] = MLS_SF(node_ab(i,1),node_ab(i,2),mls);
    min_rcondA = min(min_rcondA,rcondA);

    rowV = nnode+i;
    Kbc(rowV,:) = 0;
    Kbc(rowV,nnode+1:end) = Nj;
    Fbc(rowV) = 0;
end

for i = yaxis_nodes(:)'
    [Nj,~,~,rcondA] = MLS_SF(node_ab(i,1),node_ab(i,2),mls);
    min_rcondA = min(min_rcondA,rcondA);

    rowU = i;
    Kbc(rowU,:) = 0;
    Kbc(rowU,1:nnode) = Nj;
    Fbc(rowU) = 0;
end
assembly_time = toc(tic_assembly);
%% ========================================================================
%  9. ROW SCALING AND LINEAR SOLUTION
% ========================================================================
row_scale = max(abs(Kbc),[],2);
if any(row_scale==0)
    error('Zero row detected in Kbc before solution.');
end

Ksolve = Kbc./row_scale;
Fsolve = Fbc./row_scale;

tic_solve = tic;
Uglobal = Ksolve\Fsolve;
solve_time = toc(tic_solve);
Ucoef = Uglobal(1:nnode);
Vcoef = Uglobal(nnode+1:end);

rcondKsolve = rcond(Ksolve);
normKsolve = norm(Ksolve,2);
rank_tol12 = rank(Ksolve,1e-12*normKsolve);
rank_tol14 = rank(Ksolve,1e-14*normKsolve);
algebraic_residual = norm(Ksolve*Uglobal-Fsolve)/max(norm(Fsolve),eps);

%% ========================================================================
%  10. FIELD-NODE RECOVERY AND BENCHMARK ERRORS
% ========================================================================
[U,V,stress_node,min_rcondA] = Recover_NodalFields( ...
    node_ab,nurbs,mls,Cm,Ucoef,Vcoef,min_rcondA);

rel_L2_u = norm(U-u_node_exact)/max(norm(u_node_exact),eps);
rel_L2_v = norm(V-v_node_exact)/max(norm(v_node_exact),eps);
rel_L2_stress = norm(stress_node(:)-stress_exact(:))/max(norm(stress_exact(:)),eps);

max_abs_u = max(abs(U-u_node_exact));
max_abs_v = max(abs(V-v_node_exact));

% Polar stress components for Lame benchmark verification
[stress_polar_node,stress_polar_exact] = ...
    CartesianToPolarStress(stress_node,stress_exact,node_xy);

rel_L2_sr = norm(stress_polar_node(:,1)-stress_polar_exact(:,1)) / ...
            max(norm(stress_polar_exact(:,1)),eps);
rel_L2_st = norm(stress_polar_node(:,2)-stress_polar_exact(:,2)) / ...
            max(norm(stress_polar_exact(:,2)),eps);
max_abs_trt = max(abs(stress_polar_node(:,3)));

%% ========================================================================
%  POINT DISPLACEMENT PROBES
%  Point A: (Ra,0), theta = 0 deg
%  Point B: (0,Ra), theta = 90 deg
% ========================================================================

% ---- Point A: r = Ra, theta = 0 deg -------------------------------
aA = a_range(1);
bA = b_range(1);

[xA,yA] = NURBS_Surface(aA,bA,nurbs);
[NA,~,~,rcondA] = MLS_SF(aA,bA,mls);
min_rcondA = min(min_rcondA,rcondA);

uA_num = NA*Ucoef;
vA_num = NA*Vcoef;

[uA_exact,vA_exact,~] = ...
    Exact_ThickCylinder(xA,yA,E,nu,ri,ro,p_i,p_o);

uA_rel_error = abs(uA_num-uA_exact)/max(abs(uA_exact),eps);


% ---- Point B: r = Ra, theta = 90 deg ------------------------------
aB = a_range(1);
bB = b_range(2);

[xB,yB] = NURBS_Surface(aB,bB,nurbs);
[NB,~,~,rcondA] = MLS_SF(aB,bB,mls);
min_rcondA = min(min_rcondA,rcondA);

uB_num = NB*Ucoef;
vB_num = NB*Vcoef;

[uB_exact,vB_exact,~] = ...
    Exact_ThickCylinder(xB,yB,E,nu,ri,ro,p_i,p_o);

vB_rel_error = abs(vB_num-vB_exact)/max(abs(vB_exact),eps);

%% ========================================================================
%  11. CONTINUOUS FIELD RECOVERY
% ========================================================================
[a_plot,b_plot] = meshgrid(linspace(a_range(1),a_range(2),nplot_a), ...
                           linspace(b_range(1),b_range(2),nplot_b));

x_plot = zeros(nplot_b,nplot_a);
y_plot = zeros(nplot_b,nplot_a);
u_plot = zeros(nplot_b,nplot_a);
v_plot = zeros(nplot_b,nplot_a);
sxx_plot = zeros(nplot_b,nplot_a);
syy_plot = zeros(nplot_b,nplot_a);
txy_plot = zeros(nplot_b,nplot_a);

srr_plot = zeros(nplot_b,nplot_a);
stt_plot = zeros(nplot_b,nplot_a);
trt_plot = zeros(nplot_b,nplot_a);

u_exact_plot = zeros(nplot_b,nplot_a);
v_exact_plot = zeros(nplot_b,nplot_a);

for ib = 1:nplot_b
    for ia = 1:nplot_a
        a = a_plot(ib,ia);
        b = b_plot(ib,ia);

        [x,y,dxda,dxdb,dyda,dydb] = NURBS_Surface(a,b,nurbs);
        [Nj,dNda,dNdb,rcondA] = MLS_SF(a,b,mls);
        min_rcondA = min(min_rcondA,rcondA);

        Jab = [dxda,dyda;dxdb,dydb];
        dNxy = Jab\[dNda;dNdb];
        dNdx = dNxy(1,:);
        dNdy = dNxy(2,:);

        u = Nj*Ucoef;
        v = Nj*Vcoef;

        dudx = dNdx*Ucoef;
        dudy = dNdy*Ucoef;
        dvdx = dNdx*Vcoef;
        dvdy = dNdy*Vcoef;

        stress = Cm*[dudx;dvdy;dudy+dvdx];
        [ue,ve,~] = Exact_ThickCylinder(x,y,E,nu,ri,ro,p_i,p_o);

        x_plot(ib,ia) = x;
        y_plot(ib,ia) = y;
        u_plot(ib,ia) = u;
        v_plot(ib,ia) = v;
        sxx_plot(ib,ia) = stress(1);
        syy_plot(ib,ia) = stress(2);
        txy_plot(ib,ia) = stress(3);

        r = hypot(x,y);
        c = x/r;
        s = y/r;

        srr_plot(ib,ia) = c^2*stress(1) + s^2*stress(2) + 2*c*s*stress(3);
        stt_plot(ib,ia) = s^2*stress(1) + c^2*stress(2) - 2*c*s*stress(3);
        trt_plot(ib,ia) = c*s*(stress(2)-stress(1)) + ...
                          (c^2-s^2)*stress(3);

        u_exact_plot(ib,ia) = ue;
        v_exact_plot(ib,ia) = ve;
    end
end

%% ========================================================================
%  12. RESULTS SUMMARY
% ========================================================================
fprintf('\n============================================================\n');
fprintf(' NDM-MLS PLANE-STRESS: QUARTER-ANNULUS THICK-WALLED CYLINDER\n');
fprintf('============================================================\n');
fprintf('Inner / outer radius [m]       : %.3f / %.3f\n',ri,ro);
fprintf('Internal / external p [Pa]     : %.3e / %.3e\n',p_i,p_o);
fprintf('NURBS degree (p,q)             : (%d,%d)\n',p,q);
fprintf('NURBS control points           : %d\n',size(Bcp,1));
fprintf('Field nodes                    : %d x %d = %d\n',mx+1,my+1,nnode);
fprintf('Degrees of freedom             : %d\n',2*nnode);
fprintf('Integration cells              : %d\n',size(cell_bounds,1));
fprintf('Gauss points per cell side     : %d\n',ng);
fprintf('MLS coordinate space           : parametric (a,b)\n');
fprintf('MLS support / weight           : global / Gaussian\n');
fprintf('MLS polynomial degree          : %d\n',mls.degree);
fprintf('MLS Gaussian scale             : %.3f\n',mls.scale);
fprintf('Fine plotting grid             : %d x %d\n',nplot_a,nplot_b);
fprintf('Minimum MLS rcond(A)           : %.3e\n',min_rcondA);
fprintf('Maximum partition error        : %.3e\n',sf_audit.max_partition_error);
fprintf('Maximum a/b reproduction error : %.3e\n',sf_audit.max_coordinate_error);
fprintf('Maximum derivative identity err: %.3e\n',sf_audit.max_derivative_error);
fprintf('Maximum x/y pullback error [m] : %.3e\n',sf_audit.max_xy_pullback_error);
fprintf('Maximum x/y derivative PB error: %.3e\n',sf_audit.max_xy_derivative_error);
fprintf('Minimum NURBS det(J)           : %.3e\n',min_detJ);
fprintf('rcond(Ksolve)                  : %.3e\n',rcondKsolve);
fprintf('rank(Ksolve), tol 1e-12/1e-14 : %d / %d of %d\n', ...
        rank_tol12,rank_tol14,2*nnode);
fprintf('Relative algebraic residual    : %.3e\n\n',algebraic_residual);

fprintf('Pressure-resultant verification\n');
fprintf('  Applied resultant Fx         : %.6e N\n',applied_resultant(1));
fprintf('  Applied resultant Fy         : %.6e N\n',applied_resultant(2));
fprintf('  Expected resultant Fx        : %.6e N\n',expected_resultant(1));
fprintf('  Expected resultant Fy        : %.6e N\n',expected_resultant(2));
fprintf('  Relative resultant error     : %.3e\n\n',resultant_rel_error);

fprintf('Lame benchmark errors\n');
fprintf('  Relative L2 error in u       : %.3e\n',rel_L2_u);
fprintf('  Relative L2 error in v       : %.3e\n',rel_L2_v);
fprintf('  Maximum |u-u_exact|          : %.3e m\n',max_abs_u);
fprintf('  Maximum |v-v_exact|          : %.3e m\n',max_abs_v);
fprintf('  Relative L2 stress error     : %.3e\n',rel_L2_stress);
fprintf('  Relative L2 error sigma_rr   : %.3e\n',rel_L2_sr);
fprintf('  Relative L2 error sigma_tt   : %.3e\n',rel_L2_st);
fprintf('  Maximum |tau_rt|             : %.3e Pa\n\n',max_abs_trt);

fprintf('Point displacement comparison\n');

fprintf('  Point A: r=Ra, theta=0 deg\n');
fprintf('  Coordinate (x,y)              : (%.6f, %.6f) m\n',xA,yA);
fprintf('  NDM u_A                       : %+.12e m\n',uA_num);
fprintf('  Exact u_A                     : %+.12e m\n',uA_exact);
fprintf('  Relative error u_A            : %.6e\n\n',uA_rel_error);

fprintf('  Point B: r=Ra, theta=90 deg\n');
fprintf('  Coordinate (x,y)              : (%.6f, %.6f) m\n',xB,yB);
fprintf('  NDM v_B                       : %+.12e m\n',vB_num);
fprintf('  Exact v_B                     : %+.12e m\n',vB_exact);
fprintf('  Relative error v_B            : %.6e\n\n',vB_rel_error);
fprintf('Timing and automatic verification\n');
fprintf('  Assembly time                 : %.4f s\n',assembly_time);
fprintf('  Solve time                    : %.4f s\n\n',solve_time);

% ===== check stresses ======================================
fprintf('sigma_rr NDM   = %.6e Pa\n',stress_polar_node(i,1));
fprintf('sigma_rr exact = %.6e Pa\n',stress_polar_exact(i,1));
fprintf('sigma_tt NDM   = %.6e Pa\n',stress_polar_node(i,2));
fprintf('sigma_tt exact = %.6e Pa\n',stress_polar_exact(i,2));
fprintf('tau_rt NDM     = %.6e Pa\n',stress_polar_node(i,3));

% ===========calculate U magnitude ==========================
U_mag = sqrt(U.^2 + V.^2);    % NDM-MLS resultant displacement

%%=========================================================

%% Check numerical stress range [Pa]

Stress_Component = {'Sigma_xx';
                    'Sigma_yy';
                    'Tau_xy';
                    'Sigma_rr';
                    'Sigma_tt';
                    'Tau_rt'};

Numerical_Min = [min(sxx_plot(:));
                 min(syy_plot(:));
                 min(txy_plot(:));
                 min(srr_plot(:));
                 min(stt_plot(:));
                 min(trt_plot(:))];

Numerical_Max = [max(sxx_plot(:));
                 max(syy_plot(:));
                 max(txy_plot(:));
                 max(srr_plot(:));
                 max(stt_plot(:));
                 max(trt_plot(:))];

Exact_Min = [-1000;
             -1000;
             -1333.333333;
             -1000;
               666.666667;
                 0];

Exact_Max = [1666.666667;
             1666.666667;
                0;
                0;
             1666.666667;
                0];

Stress_Range = table(Stress_Component, ...
                     Numerical_Min,Numerical_Max, ...
                     Exact_Min,Exact_Max);

disp('Comparison of stress ranges [Pa]');
disp(Stress_Range);
%% ========================================================================
%  13. VISUALISATION
% ========================================================================
%  Plotting uses continuous MLS recovery and exact NURBS geometry.
%  Stress colour limits suppress insignificant numerical noise.
outline_color = [0.20 0.20 0.20];
axis_fontsize = 24;
colorbar_fontsize = 24;

figure('Color','w','Name','NDM thick-cylinder displacement contours');
subplot(1,2,1)
surf(x_plot,y_plot,zeros(size(x_plot)),u_plot,'EdgeColor','none','FaceColor','interp');
view(2); hold on
Plot_NURBS_Boundary(nurbs,outline_color,0.85);
axis equal tight; box on; grid off
set(gca,'FontSize', axis_fontsize)
xlabel('x [m]'); ylabel('y [m]'); title('Displacement, u [m]');
colormap(gca,'jet'); 
    cb = colorbar;
    cb.FontSize = colorbar_fontsize;

subplot(1,2,2)
surf(x_plot,y_plot,zeros(size(x_plot)),v_plot,'EdgeColor','none','FaceColor','interp');
view(2); hold on
Plot_NURBS_Boundary(nurbs,outline_color,0.85);
axis equal tight; box on; grid off
set(gca,'FontSize', axis_fontsize)
xlabel('x [m]'); ylabel('y [m]'); title('Displacement, v [m]');
colormap(gca,'jet');
    cb = colorbar;
    cb.FontSize = colorbar_fontsize;


%% =========13.2 Cartesian stress contours ==============================

figure('Color','w','Name','NDM thick-cylinder Cartesian stress contours');

cart_titles = {'\sigma_{xx} [Pa]', ...
               '\sigma_{yy} [Pa]', ...
               '\tau_{xy} [Pa]'};

cart_stress = {sxx_plot, ...
               syy_plot, ...
               txy_plot};

% Fixed colorbar limits [Pa]
cart_clim = [-1000, 2000;
             -1000, 2000;
             -1500,    0];

% Fixed colorbar intervals
cart_ticks = {-1000:500:2000, ...
              -1000:500:2000, ...
              -1500:250:0};

for ks = 1:3

    subplot(1,3,ks)

    surf(x_plot,y_plot,zeros(size(x_plot)),cart_stress{ks}, ...
         'EdgeColor','none','FaceColor','interp');

    view(2);
    hold on

    Plot_NURBS_Boundary(nurbs,outline_color,0.85);

    axis equal tight;
    box on;
    grid off;
    set(gca,'FontSize', axis_fontsize)
    xlabel('x [m]');
    ylabel('y [m]');
    title(cart_titles{ks});

    colormap(gca,'jet');
  
     clim(cart_clim(ks,:));
    cb = colorbar;
    cb.Ticks = cart_ticks{ks};
    cb.FontSize = axis_fontsize;

end


%% =======================================================


figure('Color','w','Name','NDM thick-cylinder polar stress contours');
stress_titles = {'\sigma_{rr} [Pa]','\sigma_{\theta\theta} [Pa]', ...
                 '\tau_{r\theta} [Pa]'};
stress_fine = {srr_plot,stt_plot,trt_plot};

% stress_scale = max(abs([srr_plot(:);stt_plot(:);trt_plot(:)]));
% rel_clim_tol = 1e-5;

polar_clim = [-1000,    0;
                500, 2000;
                 -1,    1];

polar_ticks = {-1000:250:0, ...
                500:250:2000, ...
                 -1:0.5:1};


for ks = 1:3
    subplot(1,3,ks)
    surf(x_plot,y_plot,zeros(size(x_plot)),stress_fine{ks}, ...
         'EdgeColor','none','FaceColor','interp');
    view(2); hold on
    Plot_NURBS_Boundary(nurbs,outline_color,0.85);
    axis equal tight; box on; grid off
    set(gca,'FontSize', axis_fontsize)
    xlabel('x [m]'); ylabel('y [m]'); title(stress_titles{ks});
    colormap(gca,'jet'); 

    % Apply fixed colorbar range
    clim(polar_clim(ks,:));

    cb = colorbar;
    cb.Ticks = polar_ticks{ks};
    cb.FontSize = axis_fontsize;
    % NDM_StableClim(stress_fine{ks}(:),stress_scale,rel_clim_tol);
end

displacement_xy = [U,V];
maximum_displacement = max(sqrt(sum(displacement_xy.^2,2)));
domain_span = max(max(node_xy,[],1)-min(node_xy,[],1));

if maximum_displacement > 0
    deformation_scale = 0.15*domain_span/maximum_displacement;
else
    deformation_scale = 1;
end

deformed_xy = node_xy+deformation_scale*displacement_xy;

figure('Color','w','Name','NDM thick-cylinder deformed grid'); hold on
a_lines = unique(node_ab(:,1));
b_lines = unique(node_ab(:,2));

Plot_InterpolatedGrid(nurbs,mls,Ucoef,Vcoef,0,a_lines,b_lines,81, ...
    [0.70 0.70 0.70],'--',0.80);
Plot_InterpolatedGrid(nurbs,mls,Ucoef,Vcoef,deformation_scale,a_lines,b_lines,81, ...
    [0.05 0.30 0.75],'-',1.15);

plot(node_xy(:,1),node_xy(:,2),'o','MarkerSize',3.5, ...
     'MarkerFaceColor','w','MarkerEdgeColor',[0.45 0.45 0.45]);
plot(deformed_xy(:,1),deformed_xy(:,2),'o','MarkerSize',3.5, ...
     'MarkerFaceColor',[0.05 0.30 0.75],'MarkerEdgeColor',[0.05 0.30 0.75]);

axis equal; box on; grid off
xlabel('x [m]'); ylabel('y [m]');
title({'NDM thick cylinder: deformed continuous MLS grid', ...
       sprintf('Displacement amplification = %.3g',deformation_scale)});

%% 13.4 Lame radial-profile verification along theta = 0
r_line = linspace(ri,ro,161);
u_num_line = zeros(size(r_line));
u_exact_line = zeros(size(r_line));
sr_num_line = zeros(size(r_line));
st_num_line = zeros(size(r_line));
sr_exact_line = zeros(size(r_line));
st_exact_line = zeros(size(r_line));

for k = 1:numel(r_line)
    a = (r_line(k)-ri)/(ro-ri);
    b = b_range(1);

    [x,y,dxda,dxdb,dyda,dydb] = NURBS_Surface(a,b,nurbs);
    [Nj,dNda,dNdb,~] = MLS_SF(a,b,mls);

    Jab = [dxda,dyda;dxdb,dydb];
    dNxy = Jab\[dNda;dNdb];
    dNdx = dNxy(1,:);
    dNdy = dNxy(2,:);

    u = Nj*Ucoef;
    v = Nj*Vcoef;

    stress = Cm*[dNdx*Ucoef;dNdy*Vcoef;dNdy*Ucoef+dNdx*Vcoef];
    [ue,~,se] = Exact_ThickCylinder(x,y,E,nu,ri,ro,p_i,p_o);

    u_num_line(k) = u;
    u_exact_line(k) = ue;

    sr_num_line(k) = stress(1);
    st_num_line(k) = stress(2);
    sr_exact_line(k) = se(1);
    st_exact_line(k) = se(2);
end

figure('Color','w','Name','Lame radial-profile verification');

subplot(1,2,1)
plot(r_line,u_exact_line,'k--','LineWidth',1.2); hold on
plot(r_line,u_num_line,'b-','LineWidth',1.2);
box on; grid on
xlabel('r [m]'); ylabel('u_r [m]');
title('Radial displacement');
legend('Exact Lame','NDM','Location','best');

subplot(1,2,2)
plot(r_line,sr_exact_line/1e6,'k--','LineWidth',1.2); hold on
plot(r_line,sr_num_line/1e6,'b-','LineWidth',1.2);
plot(r_line,st_exact_line/1e6,'k:','LineWidth',1.4);
plot(r_line,st_num_line/1e6,'b-.','LineWidth',1.2);
box on; grid on
xlabel('r [m]'); ylabel('Stress [MPa]');
title('Radial and hoop stresses');
legend('\sigma_{rr} exact','\sigma_{rr} NDM', ...
       '\sigma_{\theta\theta} exact','\sigma_{\theta\theta} NDM', ...
       'Location','best');





%% Resultant displacement magnitude contour
U_mag_plot = sqrt(u_plot.^2 + v_plot.^2);

figure('Color','w','Name','NDM thick-cylinder displacement magnitude');

surf(x_plot,y_plot,zeros(size(x_plot)),U_mag_plot, ...
    'EdgeColor','none','FaceColor','interp');

view(2); hold on

Plot_NURBS_Boundary(nurbs,outline_color,0.85);

axis equal tight;
box on;
grid off;

xlabel('x [m]');
ylabel('y [m]');
title('Resultant Displacement Ye et al(2021), |U| [m]');

colormap(gca,'jet');
colorbar;

%% 13.5 Integration background
figure('Color','w','Name','NDM integration background overlay'); hold on
cell_color = [0.20 0.45 0.80];
gauss_color = [0.10 0.10 0.10];
%node_color = [0.90 0.20 0.20];
node_color = [0 0 1];   % Blue field nodes
centre_color = [0.10 0.60 0.25];
knot_color = [0.72 0.72 0.72];
%control_color = [0.62 0.62 0.62];
control_color = [1 0 0];   %Red field nodes


for i = 1:nnode
    cb = cell_bounds(i,:);
    Plot_IntegrationCell(cb,nurbs,cell_color,0.70,31);

    % centre_ab = [0.5*(cb(1)+cb(2)),0.5*(cb(3)+cb(4))];
    % [xc,yc] = NURBS_Surface(centre_ab(1),centre_ab(2),nurbs);
    % plot(xc,yc,'+','Color',centre_color,'MarkerSize',4.5,'LineWidth',0.85);

    Plot_CellSideGaussPoints(cb,gp,nurbs,gauss_color);
end
% % 
% plot(node_xy(:,1),node_xy(:,2),'o','MarkerSize',5, ...
%      'MarkerFaceColor',node_color,'MarkerEdgeColor','k','LineWidth',0.5);
% 
% Plot_NURBS_KnotSpans(nurbs,knot_color);
% Plot_NURBS_ControlNet(nurbs,control_color);
% Plot_NURBS_Boundary(nurbs,[0 0 0],1.0);


%% Plot NDM-MLS field nodes
hNodes = plot(node_xy(:,1),node_xy(:,2),'bo', ...
    'MarkerFaceColor',node_color, ...
    'MarkerSize',5, ...
    'DisplayName','NDM-MLS Field Nodes');

%% Plot NURBS control points
CP = nurbs.Bcp;

hCP = plot(CP(:,1),CP(:,2),'rs', ...
    'MarkerFaceColor',control_color, ...
    'MarkerSize',7, ...
    'DisplayName','NURBS Control Points');

%% Plot perimeter control polygon only
% Control points are ordered:
% P1, P2, P3, P4, P5, P6

% Bottom radial boundary: P1-P2
plot(CP([1 2],1),CP([1 2],2),'r--', ...
    'LineWidth',1.0,'HandleVisibility','off');

% Outer arc control polygon: P2-P4-P6
plot(CP([2 4 6],1),CP([2 4 6],2),'r--', ...
    'LineWidth',1.0,'HandleVisibility','off');

% Left radial boundary: P6-P5
plot(CP([6 5],1),CP([6 5],2),'r--', ...
    'LineWidth',1.0,'HandleVisibility','off');

% Inner arc control polygon: P5-P3-P1
plot(CP([5 3 1],1),CP([5 3 1],2),'r--', ...
    'LineWidth',1.0,'HandleVisibility','off');

%% Exact NURBS geometry boundary
Plot_NURBS_Boundary(nurbs,[0 0 0],1.0);

%% Legend
legend([hNodes,hCP], ...
    {'NDM-MLS Field Nodes','NURBS Control Points'}, ...
    'Location','northeast', ...
    'FontSize',9, ...
    'Box','on');


axis equal tight; box on; grid off
xlabel('x [m]'); ylabel('y [m]');
title(sprintf('Quarter-annulus NDM background: %d cells, %d nodes, %d Gauss points/side', ...
      nnode,nnode,ng));

figure('Color','w','Name','NDM thick-cylinder boundary conditions'); hold on
Plot_NURBS_Boundary(nurbs,[0 0 0],0.9);

plot(node_xy(bottom_nodes,1),node_xy(bottom_nodes,2),'v','MarkerSize',6, ...
     'MarkerFaceColor',[0.15 0.40 0.85],'MarkerEdgeColor','k');
plot(node_xy(yaxis_nodes,1),node_xy(yaxis_nodes,2),'>','MarkerSize',6, ...
     'MarkerFaceColor',[0.15 0.40 0.85],'MarkerEdgeColor','k');

% Inner pressure arrows
patch_cb = [a_range(1),a_range(2),b_range(1),b_range(2)];
svec = linspace(-0.85,0.85,11);
arrow_data = zeros(numel(svec),4);

for k = 1:numel(svec)
    [a,b,~] = Cell_SideMapping(patch_cb,4,svec(k));
    [x,y,dxda,dxdb,dyda,dydb] = NURBS_Surface(a,b,nurbs);
    [nx,ny] = Boundary_UnitNormal(4,dxda,dxdb,dyda,dydb);

    arrow_data(k,:) = [x,y,-p_i*nx,-p_i*ny];
end

arrow_scale = 0.12*domain_span/p_i;
quiver(arrow_data(:,1),arrow_data(:,2), ...
       arrow_scale*arrow_data(:,3),arrow_scale*arrow_data(:,4),0, ...
       'Color',[0.80 0.10 0.10],'LineWidth',1.1,'MaxHeadSize',0.7);

Plot_NURBS_PatchSide(nurbs,2,[0.20 0.60 0.25],'--',1.0);

axis equal tight; box on; grid off
xlabel('x [m]'); ylabel('y [m]');
title('Thick-walled cylinder: symmetry and pressure boundary conditions');


function [u,v,stress] = Exact_ThickCylinder(x,y,E,nu,ri,ro,p_i,p_o)
% Lame solution for a thick cylinder in plane stress.

r = sqrt(x.^2+y.^2);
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

stress = [sxx(:),syy(:),txy(:)];
end


%% ============================================================
% 13.6 NURBS CONTROL POINTS AND CONTROL MESH
% ============================================================

figure('Color','w','Name','NURBS Control Points and Control Mesh');
hold on;

CP = nurbs.Bcp;

% Control point numbering:
% P1 = (ri,0)
% P2 = (ro,0)
% P3 = (ri,ri)
% P4 = (ro,ro)
% P5 = (0,ri)
% P6 = (0,ro)

%% Plot control mesh along the perimeter

% Bottom radial boundary
plot(CP([1 2],1),CP([1 2],2),'b--', ...
    'LineWidth',0.9,'HandleVisibility','off');

% Outer circular arc control polygon
plot(CP([2 4 6],1),CP([2 4 6],2),'b--', ...
    'LineWidth',0.9,'HandleVisibility','off');

% Left radial boundary
plot(CP([6 5],1),CP([6 5],2),'b--', ...
    'LineWidth',0.9,'HandleVisibility','off');

% Inner circular arc control polygon
plot(CP([5 3 1],1),CP([5 3 1],2),'b--', ...
    'LineWidth',0.9,'HandleVisibility','off');

%% Plot exact NURBS geometry
Plot_NURBS_Boundary(nurbs,[1 0 0],1.0);

%% Plot NURBS control points
hCP = plot(CP(:,1),CP(:,2),'bo', ...
    'MarkerFaceColor',[0 0 0.5], ...
    'MarkerEdgeColor',[0 0 0.5], ...
    'MarkerSize',9, ...
    'DisplayName','NURBS Control Points');

%% Label control points
for i = 1:size(CP,1)
    text(CP(i,1)+0.045,CP(i,2)+0.045, ...
        sprintf('P%d',i), ...
        'FontSize',10, ...
        'Color','k');
end

%% Plot legend handles
hMesh = plot(nan,nan,'b:', ...
    'LineWidth',0.9, ...
    'DisplayName','NURBS Control Mesh');

hBoundary = plot(nan,nan,'r-', ...
    'LineWidth',1.3, ...
    'DisplayName','Exact NURBS Boundary');

legend([hCP,hMesh,hBoundary], ...
    {'NURBS Control Points', ...
     'NURBS Control Mesh', ...
     'Exact NURBS Boundary'}, ...
    'Location','northeast', ...
    'FontSize',9, ...
    'Box','on');

%% Figure formatting
axis equal;
xlim([-0.15 2.35]);
ylim([-0.15 2.35]);

xlabel('x [m]');
ylabel('y [m]');
title('NURBS Control Points and Control Mesh');

box on;
grid off;
hold off;

%% ========================================================================
%  LOCAL FUNCTIONS
% ========================================================================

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

function [U,V,stress_node,min_rcondA] = Recover_NodalFields( ...
    node_ab,nurbs,mls,Cm,Ucoef,Vcoef,min_rcondA)

nnode = size(node_ab,1);
U = zeros(nnode,1);
V = zeros(nnode,1);
stress_node = zeros(nnode,3);

for i = 1:nnode
    a = node_ab(i,1);
    b = node_ab(i,2);

    [Nj,dNda,dNdb,rcondA] = MLS_SF(a,b,mls);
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

function [a,b,Jsn] = Cell_SideMapping(cb,side,xi)
a1 = cb(1); a2 = cb(2);
b1 = cb(3); b2 = cb(4);

switch side
    case 1      % S1: b=b_min, x-axis radial edge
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

if size(Bcp,1) ~= nca*ncb || numel(wcp) ~= nca*ncb
    error('NURBS_Surface: inconsistent control points, weights, knots or degrees.');
end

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

if abs(W) < eps
    error('NURBS_Surface: zero rational denominator.');
end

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
U = U(:)';
m = numel(U);
tol = 100*eps(max(1,max(abs(U))));
Nprev = zeros(1,m-1);

if abs(u-U(end)) <= tol
    id = find(U(2:end)-U(1:end-1)>tol,1,'last');
    Nprev(id) = 1;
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

function [Nj,dNda,dNdb,rcondA] = MLS_SF(a,b,mls)
% PARAMETRIC-NATIVE MLS shape functions and analytical first derivatives.
% This function intentionally has no access to node_xy or NURBS geometry.

ab = mls.node_ab;
an = ab(:,1);
bn = ab(:,2);

da = a-an;
db = b-bn;
s2 = mls.scale^2;

w  = exp(-(da.^2+db.^2)/s2);
wa = -2*da/s2.*w;
wb = -2*db/s2.*w;

switch mls.degree
    case 1
        pnode = [ones(size(an)),an,bn];
        p  = [1;a;b];
        pa = [0;1;0];
        pb = [0;0;1];

    case 2
        pnode = [ones(size(an)),an,bn,an.^2,an.*bn,bn.^2];
        p  = [1;a;b;a^2;a*b;b^2];
        pa = [0;1;0;2*a;b;0];
        pb = [0;0;1;0;a;2*b];

    case 3
        pnode = [ones(size(an)),an,bn,an.^2,an.*bn,bn.^2, ...
                 an.^3,an.^2.*bn,an.*bn.^2,bn.^3];

        p  = [1;a;b;a^2;a*b;b^2;a^3;a^2*b;a*b^2;b^3];
        pa = [0;1;0;2*a;b;0;3*a^2;2*a*b;b^2;0];
        pb = [0;0;1;0;a;2*b;0;a^2;2*a*b;3*b^2];

    otherwise
        error('MLS_SF: mls.degree must be 1, 2 or 3.');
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

function audit = Audit_MLS_Parametric(mls,nurbs,node_xy,a_range,b_range,nq)
% Audit intrinsic parametric consistency and the separate physical pullback
% reproduction induced by the curved NURBS geometry.

an = mls.node_ab(:,1);
bn = mls.node_ab(:,2);
xn = node_xy(:,1);
yn = node_xy(:,2);

audit.max_partition_error = 0;
audit.max_coordinate_error = 0;
audit.max_derivative_error = 0;
audit.max_xy_pullback_error = 0;
audit.max_xy_derivative_error = 0;
audit.min_rcondA = inf;

for b = linspace(b_range(1),b_range(2),nq)
    for a = linspace(a_range(1),a_range(2),nq)
        [Nj,dNda,dNdb,rcondA] = MLS_SF(a,b,mls);
        [x,y,dxda,dxdb,dyda,dydb] = NURBS_Surface(a,b,nurbs);

        audit.max_partition_error = max(audit.max_partition_error, ...
                                         abs(sum(Nj)-1));
        audit.max_coordinate_error = max(audit.max_coordinate_error,max([ ...
            abs(Nj*an-a),abs(Nj*bn-b)]));
        audit.max_derivative_error = max(audit.max_derivative_error,max([ ...
            abs(sum(dNda)),abs(sum(dNdb)), ...
            abs(dNda*an-1),abs(dNda*bn), ...
            abs(dNdb*an),abs(dNdb*bn-1)]));
        audit.max_xy_pullback_error = max(audit.max_xy_pullback_error,max([ ...
            abs(Nj*xn-x),abs(Nj*yn-y)]));
        audit.max_xy_derivative_error = max( ...
            audit.max_xy_derivative_error,max([ ...
            abs(dNda*xn-dxda),abs(dNdb*xn-dxdb), ...
            abs(dNda*yn-dyda),abs(dNdb*yn-dydb)]));
        audit.min_rcondA = min(audit.min_rcondA,rcondA);
    end
end
end

function [gp,gw] = NDM_Gauss(ng)
if ~isscalar(ng) || ng ~= round(ng) || ng < 1 || ng > 9
    error('NDM_Gauss: ng must be an integer between 1 and 9.');
end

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

function Plot_NURBS_Boundary(nurbs,line_color,line_width)
for side = 1:4
    Plot_NURBS_PatchSide(nurbs,side,line_color,'-',line_width);
end
end

function Plot_NURBS_PatchSide(nurbs,side,line_color,line_style,line_width)
ns = 161;
xi_vec = linspace(-1,1,ns);
[a_range,b_range] = NURBS_ParametricBounds(nurbs);
patch_cb = [a_range(1),a_range(2),b_range(1),b_range(2)];
xy = zeros(ns,2);

for k = 1:ns
    [a,b,~] = Cell_SideMapping(patch_cb,side,xi_vec(k));
    [xy(k,1),xy(k,2)] = NURBS_Surface(a,b,nurbs);
end

plot(xy(:,1),xy(:,2),line_style,'Color',line_color, ...
     'LineWidth',line_width,'HandleVisibility','off');
end

function Plot_InterpolatedGrid(nurbs,mls,Ucoef,Vcoef,def_scale, ...
    a_lines,b_lines,ns,line_color,line_style,line_width)

[a_range,b_range] = NURBS_ParametricBounds(nurbs);

for ia = 1:numel(a_lines)
    a = a_lines(ia);
    bvec = linspace(b_range(1),b_range(2),ns);
    xy = zeros(ns,2);

    for k = 1:ns
        b = bvec(k);
        [x,y] = NURBS_Surface(a,b,nurbs);
        [Nj,~,~,~] = MLS_SF(a,b,mls);

        xy(k,:) = [x+def_scale*(Nj*Ucoef), ...
                   y+def_scale*(Nj*Vcoef)];
    end

    plot(xy(:,1),xy(:,2),'Color',line_color, ...
         'LineStyle',line_style,'LineWidth',line_width, ...
         'HandleVisibility','off');
end

for ib = 1:numel(b_lines)
    b = b_lines(ib);
    avec = linspace(a_range(1),a_range(2),ns);
    xy = zeros(ns,2);

    for k = 1:ns
        a = avec(k);
        [x,y] = NURBS_Surface(a,b,nurbs);
        [Nj,~,~,~] = MLS_SF(a,b,mls);

        xy(k,:) = [x+def_scale*(Nj*Ucoef), ...
                   y+def_scale*(Nj*Vcoef)];
    end

    plot(xy(:,1),xy(:,2),'Color',line_color, ...
         'LineStyle',line_style,'LineWidth',line_width, ...
         'HandleVisibility','off');
end
end

function Plot_IntegrationCell(cb,nurbs,line_color,line_width,ns)
for side = 1:4
    xi_vec = linspace(-1,1,ns);
    xy = zeros(ns,2);

    for k = 1:ns
        [a,b,~] = Cell_SideMapping(cb,side,xi_vec(k));
        [xy(k,1),xy(k,2)] = NURBS_Surface(a,b,nurbs);
    end

    plot(xy(:,1),xy(:,2),'-','Color',line_color, ...
         'LineWidth',line_width,'HandleVisibility','off');
end
end

function Plot_CellSideGaussPoints(cb,gp,nurbs,gauss_color)
for side = 1:4
    for ig = 1:numel(gp)
        [a,b,~] = Cell_SideMapping(cb,side,gp(ig));
        [x,y] = NURBS_Surface(a,b,nurbs);
        plot(x,y,'.','Color',gauss_color,'MarkerSize',6, ...
             'HandleVisibility','off');
    end
end
end

function Plot_NURBS_KnotSpans(nurbs,line_color)
[a_range,b_range] = NURBS_ParametricBounds(nurbs);

a_knots = unique(nurbs.knot_a);
b_knots = unique(nurbs.knot_b);
a_knots = a_knots(a_knots >= a_range(1) & a_knots <= a_range(2));
b_knots = b_knots(b_knots >= b_range(1) & b_knots <= b_range(2));

ns = 121;

for ia = 1:numel(a_knots)
    a = a_knots(ia);
    bvec = linspace(b_range(1),b_range(2),ns);
    xy = zeros(ns,2);

    for k = 1:ns
        [xy(k,1),xy(k,2)] = NURBS_Surface(a,bvec(k),nurbs);
    end

    plot(xy(:,1),xy(:,2),'--','Color',line_color, ...
         'LineWidth',0.75,'HandleVisibility','off');
end

for ib = 1:numel(b_knots)
    b = b_knots(ib);
    avec = linspace(a_range(1),a_range(2),ns);
    xy = zeros(ns,2);

    for k = 1:ns
        [xy(k,1),xy(k,2)] = NURBS_Surface(avec(k),b,nurbs);
    end

    plot(xy(:,1),xy(:,2),'--','Color',line_color, ...
         'LineWidth',0.75,'HandleVisibility','off');
end
end

function Plot_NURBS_ControlNet(nurbs,line_color)
nca = numel(nurbs.knot_a)-nurbs.p-1;
ncb = numel(nurbs.knot_b)-nurbs.q-1;
Bcp = nurbs.Bcp;

X = reshape(Bcp(:,1),nca,ncb);
Y = reshape(Bcp(:,2),nca,ncb);

for jb = 1:ncb
    plot(X(:,jb),Y(:,jb),'-','Color',line_color, ...
         'LineWidth',0.75,'HandleVisibility','off');
end

for ia = 1:nca
    plot(X(ia,:),Y(ia,:),'-','Color',line_color, ...
         'LineWidth',0.75,'HandleVisibility','off');
end

plot(Bcp(:,1),Bcp(:,2),'s','MarkerSize',8, ...
     'MarkerFaceColor','none','MarkerEdgeColor',line_color, ...
     'LineWidth',0.8,'HandleVisibility','off');
end

function [stress_polar,stress_polar_exact] = ...
    CartesianToPolarStress(stress_cart,stress_exact,node_xy)
% Transform [sigma_xx,sigma_yy,tau_xy] to [sigma_rr,sigma_tt,tau_rt].

x = node_xy(:,1);
y = node_xy(:,2);
r = hypot(x,y);

c = x./r;
s = y./r;

stress_polar = zeros(size(stress_cart));
stress_polar_exact = zeros(size(stress_exact));

for k = 1:size(stress_cart,1)
    T = [c(k)^2, s(k)^2,  2*c(k)*s(k);
         s(k)^2, c(k)^2, -2*c(k)*s(k);
        -c(k)*s(k), c(k)*s(k), c(k)^2-s(k)^2];

    stress_polar(k,:) = (T*stress_cart(k,:).').';
    stress_polar_exact(k,:) = (T*stress_exact(k,:).').';
end
end

function NDM_StableClim(cdata,stress_scale,rel_tol)
% Prevent insignificant numerical noise from dominating the colour scale.

cmin = min(cdata);
cmax = max(cdata);
cmean = mean(cdata);

reference = max(stress_scale,1e-12);
range_tol = rel_tol*reference;

if (cmax-cmin) <= range_tol
    clim(cmean+[-range_tol,range_tol]);
end
end
