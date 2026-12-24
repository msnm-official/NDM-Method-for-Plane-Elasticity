% ========================================================================
% File    : NDM_CANTILEVER_PS.m
% Project : NDM 2.0 - 2D Plane-Stress Standalone Benchmarks
% Case    : Timoshenko Cantilever Beam Benchmark
%
% Method  : NURBS-Divergence-Meshless (NDM) Method
% Geometry: Exact NURBS mapping (bilinear rectangle)
% Field   : Moving Least Squares (MLS) approximation, cubic basis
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
% Locked formulation:
%   - MLS nodes, distance, support, polynomial basis and derivatives use
%     only NURBS parametric coordinates (a,b).
%   - Physical derivatives enter only through the NURBS Jacobian.
%   - The NDM C-D-A-B-K construction remains explicit in MAIN.
%
% Reference (Python v2, source script
% NDM_PS_Rectangle_Timoshenko_v2p0_standard.py):
%   relative L2 u       : 2.910e-13
%   relative L2 v       : 2.073e-13
%   relative L2 stress  : 1.915e-12
%   algebraic residual  : 1.188e-13
%   tip-v rel. error    : 2.467e-13
% ========================================================================

clc; clear; close all;

%% ========================================================================
%  1. MATERIAL, GEOMETRY AND END-LOAD DATA
% ========================================================================
E  = 3.0e10;
nu = 0.30;
t  = 1;

Cm = (E/(1-nu^2))*[1,nu,0;
                   nu,1,0;
                   0,0,(1-nu)/2];

L    = 48;
H    = 12;
ymin = -H/2;
ymax = H/2;

P = 1000.0;                     % End-load resultant on x=L [N]


%% ========================================================================
%  2. EXACT RECTANGLE NURBS GEOMETRY
%  a-direction: x, b-direction: y. Bilinear (p=q=1), exact for a rectangle.
%
%  S1: bottom edge   (b = b_min)  -> traction-free
%  S2: right edge    (a = a_max)  -> prescribed parabolic end traction
%  S3: top edge      (b = b_max)  -> traction-free
%  S4: left edge     (a = a_min)  -> essential displacement boundary
% ========================================================================
p = 1;
q = 1;

knot_a = [0 0 1 1];
knot_b = [0 0 1 1];

Bcp = [0,ymin;
       L,ymin;
       0,ymax;
       L,ymax];

wcp = [1;
       1;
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
mx = 16;                        % 17 field nodes in a(x)-direction
my = 4;                         % 5 field nodes in b(y)-direction
ng = 5;                         % Gauss points per cell side


nplot_a = 121;
nplot_b = 81;

[node_ab,node_xy] = Create_FieldNodes(mx,my,nurbs);
nnode = size(node_ab,1);

cell_bounds = Create_IntegrationCells(mx,my,nurbs);
[gp,gw] = NDM_Gauss(ng);

%% ========================================================================
%  4. PARAMETRIC-NATIVE MLS FIELD APPROXIMATION
%  No physical nodal coordinates are stored in mls. Cubic basis only,
%  consistent with the validated formulation of this benchmark.
% ========================================================================
mls.degree  = 3;
mls.scale   = 0.65;             % Stable full-rank baseline in unit parametric domain
mls.node_ab = node_ab;

[a_range,b_range] = NURBS_ParametricBounds(nurbs);
tol_boundary = 1e-12;

%% ========================================================================
%  5. EXACT TIMOSHENKO SOLUTION AT FIELD NODES
% ========================================================================
[u_node_exact,v_node_exact,stress_exact] = ...
    Exact_Timoshenko(node_xy(:,1),node_xy(:,2),E,nu,t,L,H,P);

%% ========================================================================
%  6. NDM GLOBAL MATRIX K
%  Left is essential (Section 8). Bottom and top are traction-free, and
%  right carries the prescribed parabolic end load (Section 7), so all
%  three are excluded from the interior K assembly here.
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
        on_right  = (side==2) && abs(cb(2)-a_range(2)) < tol_boundary;
        on_top    = (side==3) && abs(cb(4)-b_range(2)) < tol_boundary;

        if on_bottom || on_right || on_top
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
%  S2 (right edge, x=L): exact parabolic shear traction from the
%  Timoshenko stress field. Bottom and top are traction-free and
%  therefore make no contribution to F.
% ========================================================================
Fx = zeros(nnode,1);
Fy = zeros(nnode,1);
applied_resultant = zeros(2,1);
side_load = 2;

for i = 1:nnode
    cb = cell_bounds(i,:);

    if abs(cb(2)-a_range(2)) >= tol_boundary
        continue
    end

    for ig = 1:ng
        [a,b,Jsn] = Cell_SideMapping(cb,side_load,gp(ig));
        [x,y,dxda,dxdb,dyda,dydb] = NURBS_Surface(a,b,nurbs);
        [nx,ny] = Boundary_UnitNormal(side_load,dxda,dxdb,dyda,dydb);

        [~,~,Sq] = Exact_Timoshenko(x,y,E,nu,t,L,H,P);
        sig = Sq(1,:);

        % Exact traction: t_bar = sigma_exact . n
        tx = sig(1)*nx+sig(3)*ny;
        ty = sig(3)*nx+sig(2)*ny;

        dsdp = Side_PhysicalMetric(side_load,dxda,dxdb,dyda,dydb);
        dF = t*[tx;ty]*dsdp*gw(ig)*Jsn;

        applied_resultant = applied_resultant+dF;
        Fx(i) = Fx(i)-dF(1);
        Fy(i) = Fy(i)-dF(2);
    end
end

F = [Fx;Fy];

% Stop assembly timer after actual K and F have been assembled
assembly_time = toc(tic_assembly);

% Diagnostic verification - excluded from assembly timing
expected_resultant = [0;-P];
resultant_rel_error = norm(applied_resultant-expected_resultant) / ...
                       norm(expected_resultant);

%% ========================================================================
%  8. ESSENTIAL BOUNDARY CONDITIONS
%  S4 (left edge, a=a_min): u = u_exact, v = v_exact, imposed through MLS
%  row replacement so the Timoshenko clamped-end condition is reproduced.
% ========================================================================
left_nodes = find(abs(node_ab(:,1)-a_range(1)) < 1e-10);

Kbc = K;
Fbc = F;

for i = left_nodes(:)'
    [Nj,~,~,rcondA] = MLS_SF(node_ab(i,1),node_ab(i,2),mls);
    min_rcondA = min(min_rcondA,rcondA);

    rowU = i;
    Kbc(rowU,:) = 0;
    Kbc(rowU,1:nnode) = Nj;
    Fbc(rowU) = u_node_exact(i);

    rowV = nnode+i;
    Kbc(rowV,:) = 0;
    Kbc(rowV,nnode+1:end) = Nj;
    Fbc(rowV) = v_node_exact(i);
end

%% ========================================================================
%  9. ROW SCALING AND LINEAR SOLUTION
% ========================================================================
row_scale = max(abs(Kbc),[],2);
if any(row_scale==0)
    error('Zero row detected in Kbc before solution.');
end

Ksolve = Kbc./row_scale;
Fsolve = Fbc./row_scale;

% Linear-system solution timing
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
max_abs_stress = max(abs(stress_node(:)-stress_exact(:)));

%% ========================================================================
%  11. CONTINUOUS FIELD RECOVERY AND TIMOSHENKO VERIFICATION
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

        x_plot(ib,ia) = x;
        y_plot(ib,ia) = y;
        u_plot(ib,ia) = u;
        v_plot(ib,ia) = v;
        sxx_plot(ib,ia) = stress(1);
        syy_plot(ib,ia) = stress(2);
        txy_plot(ib,ia) = stress(3);
    end
end

% Exact field on the same fine plotting grid, for grid-wise error checks.
[u_plot_exact,v_plot_exact,S_plot_exact] = ...
    Exact_Timoshenko(x_plot(:),y_plot(:),E,nu,t,L,H,P);

u_plot_exact = reshape(u_plot_exact,size(x_plot));
v_plot_exact = reshape(v_plot_exact,size(x_plot));
sxx_plot_exact = reshape(S_plot_exact(:,1),size(x_plot));
syy_plot_exact = reshape(S_plot_exact(:,2),size(x_plot));
txy_plot_exact = reshape(S_plot_exact(:,3),size(x_plot));

max_grid_u_error = max(abs(u_plot(:)-u_plot_exact(:)));
max_grid_v_error = max(abs(v_plot(:)-v_plot_exact(:)));
max_grid_stress_error = max(sqrt( ...
    (sxx_plot(:)-sxx_plot_exact(:)).^2 + ...
    (syy_plot(:)-syy_plot_exact(:)).^2 + ...
    (txy_plot(:)-txy_plot_exact(:)).^2));

% Tip-deflection probe at (a_max, mid-height), the classical Timoshenko
% cantilever verification metric.
a_tip = a_range(2);
b_tip = mean(b_range);

[N_tip,~,~,rcondA_tip] = MLS_SF(a_tip,b_tip,mls);
min_rcondA = min(min_rcondA,rcondA_tip);

tip_v_num = N_tip*Vcoef;
[x_tip,y_tip] = NURBS_Surface(a_tip,b_tip,nurbs);
[~,tip_v_exact_full,~] = Exact_Timoshenko(x_tip,y_tip,E,nu,t,L,H,P);
tip_v_exact = tip_v_exact_full(1);
tip_v_rel_error = abs(tip_v_num-tip_v_exact)/max(abs(tip_v_exact),eps);

%% Point A displacement probe at free-end centre: A = (L,0)

a_A = a_range(2);          % x = L
b_A = mean(b_range);       % y = 0

[N_A,~,~,rcondA_A] = MLS_SF(a_A,b_A,mls);
min_rcondA = min(min_rcondA,rcondA_A);

% NDM-MLS displacement at Point A
u_A_num = N_A*Ucoef;
v_A_num = N_A*Vcoef;

% Physical coordinate of Point A
[x_A,y_A] = NURBS_Surface(a_A,b_A,nurbs);

% Exact Timoshenko displacement at Point A
[u_A_exact_full,v_A_exact_full,~] = ...
    Exact_Timoshenko(x_A,y_A,E,nu,t,L,H,P);

u_A_exact = u_A_exact_full(1);
v_A_exact = v_A_exact_full(1);

% Relative errors
u_A_rel_error = abs(u_A_num-u_A_exact) / ...
                max(abs(u_A_exact),eps);

v_A_rel_error = abs(v_A_num-v_A_exact) / ...
                max(abs(v_A_exact),eps);




%% ========================================================================
%  12. RESULTS SUMMARY
% ========================================================================
fprintf('\n============================================================\n');
fprintf(' NDM-MLS PLANE-STRESS: TIMOSHENKO CANTILEVER BEAM\n');
fprintf('============================================================\n');
fprintf('Beam L x H [m]                   : %.6f x %.6f\n',L,H);
fprintf('End-load resultant P             : %.6e N\n',P);
fprintf('NURBS degree (p,q)               : (%d,%d)\n',p,q);
fprintf('NURBS control points             : %d\n',size(Bcp,1));
fprintf('Field nodes                      : %d x %d = %d\n',mx+1,my+1,nnode);
fprintf('Degrees of freedom               : %d\n',2*nnode);
fprintf('Integration cells                : %d\n',size(cell_bounds,1));
fprintf('Gauss points per cell side       : %d\n',ng);
fprintf('MLS coordinate space             : parametric (a,b)\n');
fprintf('MLS support / weight             : global / Gaussian\n');
fprintf('MLS polynomial degree            : %d\n',mls.degree);
fprintf('MLS Gaussian scale               : %.3f\n',mls.scale);
fprintf('Fine plotting grid               : %d x %d\n',nplot_a,nplot_b);
fprintf('Minimum MLS rcond(A)             : %.3e\n',min_rcondA);
fprintf('Maximum partition error          : %.3e\n',sf_audit.max_partition_error);
fprintf('Maximum a/b reproduction error   : %.3e\n',sf_audit.max_coordinate_error);
fprintf('Maximum derivative identity err  : %.3e\n',sf_audit.max_derivative_error);
fprintf('Maximum x/y pullback error [m]   : %.3e\n',sf_audit.max_xy_pullback_error);
fprintf('Maximum x/y derivative PB error  : %.3e\n',sf_audit.max_xy_derivative_error);
fprintf('Minimum NURBS det(J)             : %.3e\n',min_detJ);
fprintf('rcond(Ksolve)                    : %.3e\n',rcondKsolve);
fprintf('rank(Ksolve), tol 1e-12/1e-14   : %d / %d of %d\n', ...
        rank_tol12,rank_tol14,2*nnode);
fprintf('Relative algebraic residual      : %.3e\n\n',algebraic_residual);

fprintf('Boundary-load verification\n');
fprintf('  Applied resultant Fx           : %.6e N\n',applied_resultant(1));
fprintf('  Applied resultant Fy           : %.6e N\n',applied_resultant(2));
fprintf('  Expected resultant Fx          : %.6e N\n',expected_resultant(1));
fprintf('  Expected resultant Fy          : %.6e N\n',expected_resultant(2));
fprintf('  Relative resultant error       : %.3e\n\n',resultant_rel_error);

fprintf('Displacement and stress errors (field nodes)\n');
fprintf('  Relative L2 error in u         : %.3e\n',rel_L2_u);
fprintf('  Relative L2 error in v         : %.3e\n',rel_L2_v);
fprintf('  Maximum |u-u_exact|            : %.3e m\n',max_abs_u);
fprintf('  Maximum |v-v_exact|            : %.3e m\n',max_abs_v);
fprintf('  Relative L2 stress error       : %.3e\n',rel_L2_stress);
fprintf('  Maximum absolute stress error  : %.3e Pa\n\n',max_abs_stress);

fprintf('Recovery-grid errors (fine plotting grid)\n');
fprintf('  Maximum |u-u_exact|            : %.3e m\n',max_grid_u_error);
fprintf('  Maximum |v-v_exact|            : %.3e m\n',max_grid_v_error);
fprintf('  Maximum stress-vector error    : %.3e Pa\n\n',max_grid_stress_error);

fprintf('Timoshenko tip-displacement probe\n');
fprintf('  Probe coordinate               : (%.6f, %.6f) m\n',x_tip,y_tip);
fprintf('  Numerical tip v                : %.12e m\n',tip_v_num);
fprintf('  Exact tip v                    : %.12e m\n',tip_v_exact);
fprintf('  Relative tip-v error           : %.3e\n\n',tip_v_rel_error);

fprintf('Point A displacement: free-end centre\n');
fprintf('  Coordinate A                   : (%.6f, %.6f) m\n',x_A,y_A);

fprintf('  NDM-MLS u_A                    : %.12e m\n',u_A_num);
fprintf('  Exact   u_A                    : %.12e m\n',u_A_exact);

fprintf('  NDM-MLS v_A                    : %.12e m\n',v_A_num);
fprintf('  Exact   v_A                    : %.12e m\n',v_A_exact);

fprintf('  Relative error u_A             : %.3e\n',u_A_rel_error);
fprintf('  Relative error v_A             : %.3e\n\n',v_A_rel_error);

fprintf('Computational time\n');
fprintf('  Assembly time                  : %.6e s\n',assembly_time);
fprintf('  Solve time                     : %.6e s\n',solve_time);


%% ========================================================================
%  13. VISUALISATION
% ========================================================================
%  Plotting uses continuous MLS recovery and exact NURBS geometry.
outline_color = [0.20 0.20 0.20];
axis_fontsize = 16;
colorbar_fontsize = 16;

%% Displacement colorbar settings

disp_clim = [-2e-6, 2e-6;    % Displacement u
             -9e-6, 0];      % Displacement v

disp_ticks = {-2e-6:1e-6:2e-6, ...
              -9e-6:3e-6:0};

%% 13.1 Displacement contours
figure('Color','w','Name','NDM Timoshenko displacement contours');
tiledlayout(1,2,'Padding','compact','TileSpacing','compact');

nexttile
contourf(x_plot,y_plot,u_plot,121,'LineStyle','none'); hold on
Plot_NURBS_Boundary(nurbs,outline_color,0.9);
axis equal tight; box on; grid off
axis equal; box on; grid off

xlim([0 48]);
ylim([-6 6]);

xticks(0:10:48);
yticks(-6:6:6);

set(gca,'FontSize',16);
xlabel('x [m]'); ylabel('y [m]'); title('Displacement, u [m]');
colormap(gca,jet(256));

clim(disp_clim(1,:));

cb = colorbar;
cb.FontSize = colorbar_fontsize;
cb.Ticks = disp_ticks{1};


nexttile
contourf(x_plot,y_plot,v_plot,121,'LineStyle','none'); hold on
Plot_NURBS_Boundary(nurbs,outline_color,0.9);
axis equal tight; box on; grid off
axis equal; box on; grid off

xlim([0 48]);
ylim([-6 6]);

xticks(0:10:48);
yticks(-6:6:6);

set(gca,'FontSize',16);
xlabel('x [m]'); ylabel('y [m]'); title('Displacement, v [m]');
colormap(gca,jet(256));

clim(disp_clim(2,:));

cb = colorbar;
cb.FontSize = colorbar_fontsize;
cb.Ticks = disp_ticks{2};
%% 13.2 Cartesian stress contours
%  Stress colour limits suppress insignificant numerical noise.
figure('Color','w','Name','NDM Timoshenko stress contours');
tiledlayout(1,3,'Padding','compact','TileSpacing','compact');

stress_titles = {'\sigma_{xx} [Pa]','\sigma_{yy} [Pa]','\tau_{xy} [Pa]'};
stress_fine = {sxx_plot,syy_plot,txy_plot};
stress_scale = max(abs([sxx_plot(:);syy_plot(:);txy_plot(:)]));
rel_clim_tol = 1e-5;

stress_clim = [-2000, 2000;     % Stress XX
               -100, 100;     % Stress YY
               -400, 150];   % Shear stress XY


for ks = 1:3
    nexttile
    contourf(x_plot,y_plot,stress_fine{ks},121,'LineStyle','none'); hold on
    Plot_NURBS_Boundary(nurbs,outline_color,0.9);
    axis equal tight; box on; grid off
    xlim([0 48]);
    ylim([-6 6]);

    xticks(0:10:48);
    yticks(-6:6:6);
    set(gca,'FontSize', axis_fontsize)
    xlabel('x [m]'); ylabel('y [m]'); title(stress_titles{ks});
    colormap(gca,'jet'); colorbar
    clim(stress_clim(ks,:));
end

%% 13.3 Deformed grid
displacement_xy = [U,V];
maximum_displacement = max(sqrt(sum(displacement_xy.^2,2)));
domain_span = max(max(node_xy,[],1)-min(node_xy,[],1));

if maximum_displacement > 0
    deformation_scale = 0.15*domain_span/maximum_displacement;
else
    deformation_scale = 1;
end

deformed_xy = node_xy+deformation_scale*displacement_xy;

figure('Color','w','Name','NDM Timoshenko deformed grid'); hold on
a_lines = unique(node_ab(:,1));
b_lines = unique(node_ab(:,2));

Plot_InterpolatedGrid(nurbs,mls,Ucoef,Vcoef,0,a_lines,b_lines,81, ...
    [0.70 0.70 0.70],'--',0.80);
Plot_InterpolatedGrid(nurbs,mls,Ucoef,Vcoef,deformation_scale,a_lines,b_lines,81, ...
    [0.85 0.00 0.00],'-',1.15);

plot(node_xy(:,1),node_xy(:,2),'o','MarkerSize',3.5, ...
     'MarkerFaceColor','w','MarkerEdgeColor',[0.45 0.45 0.45]);
plot(deformed_xy(:,1),deformed_xy(:,2),'o','MarkerSize',3.5, ...
     'MarkerFaceColor',[0.85 0.00 0.00],'MarkerEdgeColor',[0.85 0.00 0.00]);

axis equal tight; box on; grid off
xlabel('x [m]'); ylabel('y [m]');
title({'NDM Timoshenko cantilever: deformed continuous MLS grid', ...
       sprintf('Displacement amplification = %.3g',deformation_scale)});

%% 13.4 Integration background
figure('Color','w','Name','NDM integration background overlay'); hold on
cell_color = [0.20 0.45 0.80];
gauss_color = [0.10 0.10 0.10];
node_color = [0.90 0.20 0.20];
centre_color = [0.10 0.60 0.25];
knot_color = [0.72 0.72 0.72];
control_color = [0.62 0.62 0.62];

for i = 1:nnode
    cb = cell_bounds(i,:);
    Plot_IntegrationCell(cb,nurbs,cell_color,0.70,31);

    centre_ab = [0.5*(cb(1)+cb(2)),0.5*(cb(3)+cb(4))];
    [xc,yc] = NURBS_Surface(centre_ab(1),centre_ab(2),nurbs);
    plot(xc,yc,'+','Color',centre_color,'MarkerSize',4.5,'LineWidth',0.85);

    Plot_CellSideGaussPoints(cb,gp,nurbs,gauss_color);
end

plot(node_xy(:,1),node_xy(:,2),'o','MarkerSize',5, ...
     'MarkerFaceColor',node_color,'MarkerEdgeColor','k','LineWidth',0.5);

Plot_NURBS_KnotSpans(nurbs,knot_color);
Plot_NURBS_ControlNet(nurbs,control_color);
Plot_NURBS_Boundary(nurbs,[0 0 0],1.0);

axis equal tight; box on; grid off
set(gca,'FontSize',16);
xlabel('x [m]'); ylabel('y [m]');
title(sprintf('Timoshenko cantilever NDM background: %d cells, %d nodes, %d Gauss points/side', ...
      nnode,nnode,ng));

%% 13.5 Boundary condition visualisation
figure('Color','w','Name','NDM Timoshenko boundary conditions'); hold on
Plot_NURBS_Boundary(nurbs,[0 0 0],0.9);

plot(node_xy(left_nodes,1),node_xy(left_nodes,2),'s','MarkerSize',6, ...
     'MarkerFaceColor',[0.15 0.40 0.85],'MarkerEdgeColor','k');

% Exact parabolic shear traction arrows on the right (loaded) edge
y_arrow = linspace(ymin,ymax,17);
x_arrow = L*ones(size(y_arrow));
I_beam = t*H^3/12;
ty_arrow = -P/(2*I_beam)*(H^2/4-y_arrow.^2);

max_traction = max(abs(ty_arrow));
if max_traction > eps
    arrow_scale = 0.10*domain_span/max_traction;
    quiver(x_arrow,y_arrow,zeros(size(y_arrow)),arrow_scale*ty_arrow,0, ...
           'Color',[0.80 0.10 0.10],'LineWidth',1.1,'MaxHeadSize',0.7);
end

axis equal tight; box on; grid off
xlabel('x [m]'); ylabel('y [m]');
title('Timoshenko cantilever: clamped end and parabolic end traction');

%% 13.6 Cross-section stress profile at x = 0.25*L
[~,ia_probe] = min(abs(x_plot(1,:)-0.25*L));

figure('Color','w','Name','NDM Timoshenko cross-section stress profiles');
tiledlayout(1,2,'Padding','compact','TileSpacing','compact');

nexttile
plot(sxx_plot(:,ia_probe)/1e6,y_plot(:,ia_probe),'-','LineWidth',1.1); hold on
plot(sxx_plot_exact(:,ia_probe)/1e6,y_plot(:,ia_probe),'--','LineWidth',1.1);
grid on; box on
xlabel('\sigma_{xx} [MPa]'); ylabel('y [m]');
title('Bending stress at x = 0.25L');
legend('NDM-MLS','Exact','Location','best');

nexttile
plot(txy_plot(:,ia_probe)/1e6,y_plot(:,ia_probe),'-','LineWidth',1.1); hold on
plot(txy_plot_exact(:,ia_probe)/1e6,y_plot(:,ia_probe),'--','LineWidth',1.1);
grid on; box on
xlabel('\tau_{xy} [MPa]'); ylabel('y [m]');
title('Shear stress at x = 0.25L');
legend('NDM-MLS','Exact','Location','best');

%% 13.7 NURBS Control Points and Control Mesh

figure('Color','w', ...
       'Name','NURBS Control Points and Control Mesh', ...
       'Position',[100 100 1200 600]);

hold on

% Font size settings
axis_fontsize = 20;
label_fontsize = 20;
legend_fontsize = 20;
point_fontsize = 18;
title_fontsize = 20;

% Colour settings
cp_color = [0 0 0.5];
mesh_color = [0.35 0.35 0.75];
boundary_color = [1 0 0];

% Extract NURBS control points
CP = nurbs.Bcp;

% Exact NURBS boundary
Plot_NURBS_Boundary(nurbs,boundary_color,1.5);

% NURBS control mesh
idx = [1 2 4 3 1];

hMesh = plot(CP(idx,1),CP(idx,2),'--', ...
    'Color',mesh_color,'LineWidth',1.5);

% NURBS control points
hCP = plot(CP(:,1),CP(:,2),'o', ...
    'MarkerSize',9, ...
    'MarkerFaceColor',cp_color, ...
    'MarkerEdgeColor',cp_color);

% Control point labels
for icp = 1:size(CP,1)
    text(CP(icp,1)+0.5,CP(icp,2)+0.5, ...
        sprintf('P%d',icp), ...
        'FontSize',point_fontsize, ...
        'Color','k');
end

% Legend handle for exact NURBS boundary
hBoundary = plot(NaN,NaN,'-', ...
    'Color',boundary_color,'LineWidth',1.5);

% Axis settings
axis equal
box on
grid off

xlim([-3 L+4]);
ylim([ymin-3 ymax+8]);

xticks(0:L/4:L);
yticks([ymin 0 ymax]);

set(gca,'FontSize',axis_fontsize, ...
        'LineWidth',1.0, ...
        'Color','w');

xlabel('x [m]','FontSize',label_fontsize);
ylabel('y [m]','FontSize',label_fontsize);

title('NURBS Control Points and Control Mesh', ...
      'FontSize',title_fontsize, ...
      'FontWeight','normal');

% Legend
legend([hCP,hMesh,hBoundary], ...
       {'NURBS Control Points', ...
        'NURBS Control Mesh', ...
        'Exact NURBS Boundary'}, ...
       'Location','northeast', ...
       'FontSize',legend_fontsize);

hold off


function [u,v,S] = Exact_Timoshenko(x,y,E,nu,t,L,H,P)
% Classical 2-D elasticity (Timoshenko-Goodier) cantilever solution.
x = x(:); y = y(:);
I = t*H^3/12;

u = P*y/(6*E*I).*((6*L-3*x).*x+(2+nu)*(y.^2-H^2/4));
v = -P/(6*E*I).*(3*nu*y.^2.*(L-x)+(4+5*nu)*H^2*x/4+(3*L-x).*x.^2);

sxx = P*(L-x).*y/I;
syy = zeros(size(x));
txy = -P/(2*I)*(H^2/4-y.^2);

S = [sxx,syy,txy];
end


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
    case 1      % S1: b=b_min, bottom edge
        a = 0.5*((a2-a1)*xi+a2+a1);
        b = b1;
        Jsn = 0.5*(a2-a1);

    case 2      % S2: a=a_max, right edge
        a = a2;
        b = 0.5*((b2-b1)*xi+b2+b1);
        Jsn = 0.5*(b2-b1);

    case 3      % S3: b=b_max, top edge
        a = 0.5*((a2-a1)*xi+a2+a1);
        b = b2;
        Jsn = 0.5*(a2-a1);

    case 4      % S4: a=a_min, left edge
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
% Cubic basis only (mls.degree = 3), matching the validated benchmark.

if mls.degree ~= 3
    error('MLS_SF: this benchmark implements the cubic MLS basis only.');
end

ab = mls.node_ab;
an = ab(:,1);
bn = ab(:,2);

da = a-an;
db = b-bn;
s2 = mls.scale^2;

w  = exp(-(da.^2+db.^2)/s2);
wa = -2*da/s2.*w;
wb = -2*db/s2.*w;

pnode = [ones(size(an)),an,bn,an.^2,an.*bn,bn.^2, ...
         an.^3,an.^2.*bn,an.*bn.^2,bn.^3];

p  = [1;a;b;a^2;a*b;b^2;a^3;a^2*b;a*b^2;b^3];
pa = [0;1;0;2*a;b;0;3*a^2;2*a*b;b^2;0];
pb = [0;0;1;0;a;2*b;0;a^2;2*a*b;3*b^2];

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
% reproduction induced by the NURBS geometry.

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