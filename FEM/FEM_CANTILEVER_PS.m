% ========================================================================
% File    : FEM_CANTILEVER_PS.m
% Project : Common 2D Plane-Stress Benchmark and Cross-Validation Suite
% Case    : Rectangle / Timoshenko Cantilever Benchmark
% Method  : Conventional isoparametric finite element method (FEM)
% Version : Standalone v2; no Q4/Q8 selection branch
% Element : Q4 plane-stress element (fixed standalone)
% Geometry: Isoparametric FEM mesh with exact rectangular NURBS reference
%
% Coordinates:
%   Element natural space : (xi,eta)
%   Physical space        : (x,y)
%
% Global displacement ordering:
%   Uglobal = [u1 ... un  v1 ... vn]^T
%
% Naming convention:
%   FEM_PS_<Geometry>_<Case>.m
%
% Baseline source:
%   NDM_PS_Rectangle_TimoshenkoCantilever.m
% ========================================================================

clc; clear; close all;

%% ========================================================================
%  1. METHOD SELECTION, MATERIAL, GEOMETRY AND LOADING
% ========================================================================
element_type = 'Q4';             % Fixed standalone element

E  = 3.0e10;                     % Young's modulus [Pa]
nu = 0.30;                       % Poisson's ratio
t  = 1;                          % Thickness [m]

Cm = (E/(1-nu^2))*[1,nu,0;       % Plane-stress constitutive matrix
                   nu,1,0;
                   0,0,(1-nu)/2];

L = 48;                         % Cantilever length [m]
H = 12;                         % Cantilever height [m]
P = 1000.0;                     % Tip shear resultant [N]
I = t*H^3/12;                   % Second moment of area [m^4]

mx = 32;                         % Elements in x-direction
my = 8;                          % Elements in y-direction

ng = 2;                          % Q4 full integration

nplot_x = 121;                   % Fine sampling for contour plots
nplot_y =81;

%% ========================================================================
%  2. EXACT NURBS REFERENCE GEOMETRY
%  Retained to match the NDM geometry definition and graphical overlays.
% ========================================================================
nurbs.p = 1;
nurbs.q = 1;
nurbs.knot_a = [0 0 1 1];
nurbs.knot_b = [0 0 1 1];
nurbs.Bcp = [0,-H/2;
             L,-H/2;
             0, H/2;
             L, H/2];
nurbs.wcp = ones(4,1);

%% ========================================================================
%  3. FEM DISCRETISATION
% ========================================================================
[node_xy,element_node] = Create_RectangleMesh(L,H,mx,my,element_type);
nnode = size(node_xy,1);
nelem = size(element_node,1);
ndof = 2*nnode;

[gp,gw] = Gauss_Legendre(ng);

%% ========================================================================
%  4. FEM FIELD APPROXIMATION
%  u = sum_j Nj uj,  v = sum_j Nj vj
% ========================================================================
nen = 4;
interpolation_description = 'bilinear isoparametric';

%% ========================================================================
%  5. EXACT TIMOSHENKO CANTILEVER SOLUTION
% ========================================================================
[u_node_exact,v_node_exact,stress_exact_node] = ...
    Exact_CantileverBeam(node_xy(:,1),node_xy(:,2),E,nu,L,H,I,P);

%% ========================================================================
%  6. FEM GLOBAL STIFFNESS MATRIX K
%  Uglobal = [u1 ... un  v1 ... vn]^T
% ========================================================================
assembly_clock = tic;
K = sparse(ndof,ndof);
min_detJ = inf;
body_gp_count = 0;

for e = 1:nelem
    conn = element_node(e,:);
    xe = node_xy(conn,1);
    ye = node_xy(conn,2);
    Ke = zeros(2*nen,2*nen);

    for ig = 1:ng
        xi = gp(ig);
        for jg = 1:ng
            eta = gp(jg);
            [~,dNdxi,dNdeta] = FEM_ShapeFunction(element_type,xi,eta);

            J = [dNdxi*xe,dNdxi*ye;
                 dNdeta*xe,dNdeta*ye];
            detJ = det(J);
            min_detJ = min(min_detJ,detJ);
            if detJ <= 0
                error('Non-positive FEM Jacobian in element %d: detJ=%.3e.',e,detJ);
            end

            dNxy = J\[dNdxi;dNdeta];
            dNdx = dNxy(1,:);
            dNdy = dNxy(2,:);
            B = [dNdx,zeros(1,nen);
                 zeros(1,nen),dNdy;
                 dNdy,dNdx];

            Wg = gw(ig)*gw(jg)*detJ*t;
            Ke = Ke + B'*Cm*B*Wg;
            body_gp_count = body_gp_count + 1;
        end
    end

    edof = [conn,nnode+conn];
    K(edof,edof) = K(edof,edof) + Ke;
end

%% ========================================================================
%  7. NATURAL BOUNDARY VECTOR F
%  Right boundary x=L: tx=0, ty=-P/(2I)*(H^2/4-y^2)
%  Bottom and top boundaries are traction-free.
% ========================================================================
F = zeros(ndof,1);
applied_resultant = zeros(2,1);
natural_gp_count = 0;

right_elements = mx:mx:nelem;
for er = 1:numel(right_elements)
    e = right_elements(er);
    conn = element_node(e,:);
    xe = node_xy(conn,1);
    ye = node_xy(conn,2);

    for ig = 1:ng
        xi = 1;                 % Right element edge
        eta = gp(ig);
        [N,~,dNdeta] = FEM_ShapeFunction(element_type,xi,eta);

        x = N*xe;
        y = N*ye;
        dxdet = dNdeta*xe;
        dydet = dNdeta*ye;
        dsdet = sqrt(dxdet^2+dydet^2);

        tx = 0;
        ty = -P/(2*I)*(H^2/4-y^2);
        dline = dsdet*gw(ig)*t;

        F(conn) = F(conn) + N'*tx*dline;
        F(nnode+conn) = F(nnode+conn) + N'*ty*dline;
        applied_resultant = applied_resultant + [tx;ty]*dline;
        natural_gp_count = natural_gp_count + 1;
    end
end

assembly_time = toc(assembly_clock);
resultant_rel_error = norm(applied_resultant-[0;-P])/max(abs(P),eps);

%% ========================================================================
%  8. ESSENTIAL BOUNDARY CONDITION
%  Exact displacements are prescribed on x=0. FEM is interpolatory, hence
%  the nodal values are imposed directly by symmetric elimination.
% ========================================================================
tol_boundary = 1e-12*max(L,H);
left_nodes = find(abs(node_xy(:,1)) <= tol_boundary);
fixed_dof = [left_nodes;nnode+left_nodes];
fixed_value = [u_node_exact(left_nodes);v_node_exact(left_nodes)];

Kbc = K;
Fbc = F-Kbc(:,fixed_dof)*fixed_value;
Kbc(:,fixed_dof) = 0;
Kbc(fixed_dof,:) = 0;
Kbc(sub2ind([ndof,ndof],fixed_dof,fixed_dof)) = 1;
Fbc(fixed_dof) = fixed_value;

%% ========================================================================
%  9. ROW SCALING, GLOBAL DIAGNOSTICS AND LINEAR SOLUTION
% ========================================================================
row_scale = full(max(abs(Kbc),[],2));
if any(row_scale == 0)
    error('Zero row detected in Kbc before solution.');
end

Ksolve = spdiags(1./row_scale,0,ndof,ndof)*Kbc;
Fsolve = Fbc./row_scale;

Ksolve_full = full(Ksolve);
rcond_Ksolve = rcond(Ksolve_full);
singular_values = svd(Ksolve_full);
rank_1e12 = sum(singular_values > 1e-12*singular_values(1));
rank_1e14 = sum(singular_values > 1e-14*singular_values(1));

solve_clock = tic;
Uglobal = Ksolve\Fsolve;
solve_time = toc(solve_clock);

algebraic_residual = norm(Ksolve*Uglobal-Fsolve)/max(norm(Fsolve),eps);
Ucoef = Uglobal(1:nnode);
Vcoef = Uglobal(nnode+1:end);

%% ========================================================================
%  10. POST-PROCESSING OF NODAL DISPLACEMENTS
% ========================================================================
recovery_clock = tic;
U = Ucoef;
V = Vcoef;

%% ========================================================================
%  11. BENCHMARK ERROR AND ENERGY MEASURES
% ========================================================================
[error_integrals,min_detJ_error] = Integrated_ErrorMeasures( ...
    node_xy,element_node,element_type,gp,gw,Cm,Ucoef,Vcoef, ...
    E,nu,L,H,I,P,t);
min_detJ = min(min_detJ,min_detJ_error);

rel_L2_u = sqrt(error_integrals.eu/error_integrals.nu);
rel_L2_v = sqrt(error_integrals.ev/error_integrals.nv);
rel_L2_stress = sqrt(error_integrals.es/error_integrals.ns);
energy_error_norm = sqrt(error_integrals.ee);
relative_energy_error = sqrt(error_integrals.ee/error_integrals.ne);

max_abs_u = max(abs(U-u_node_exact));
max_abs_v = max(abs(V-v_node_exact));

[tip_element,tip_xi,tip_eta] = Find_ElementNaturalCoordinate( ...
    L,0,L,H,mx,my,element_type);
tip_conn = element_node(tip_element,:);
[Ntip,~,~] = FEM_ShapeFunction(element_type,tip_xi,tip_eta);
tip_v_num = Ntip*Vcoef(tip_conn);
[~,tip_v_exact,~] = Exact_CantileverBeam(L,0,E,nu,L,H,I,P);
tip_rel_error = abs(tip_v_num-tip_v_exact)/max(abs(tip_v_exact),eps);

%% ========================================================================
%  12. CONTINUOUS FIELD RECOVERY FOR VISUALISATION
% ========================================================================
[x_plot,y_plot,u_plot,v_plot,sxx_plot,syy_plot,txy_plot] = ...
    Recover_ContinuousFields(L,H,mx,my,nplot_x,nplot_y, ...
    node_xy,element_node,element_type,Cm,Ucoef,Vcoef);

recovery_time = toc(recovery_clock);
core_time = assembly_time+solve_time+recovery_time;

%% ========================================================================
%  13. RESULTS SUMMARY
% ========================================================================
nnz_Kbc = nnz(Kbc);
matrix_density = nnz_Kbc/(ndof^2);
minimum_nurbs_detJ = L*H;

fprintf('\n============================================================\n');
fprintf(' FEM PLANE-STRESS: TIMOSHENKO CANTILEVER BENCHMARK\n');
fprintf('============================================================\n');
fprintf('Finite element type             : %s\n',upper(element_type));
fprintf('Interpolation                   : %s\n',interpolation_description);
fprintf('NURBS reference degree (p,q)    : (%d,%d)\n',nurbs.p,nurbs.q);
fprintf('NURBS reference control points  : %d\n',size(nurbs.Bcp,1));
fprintf('Element divisions               : %d x %d\n',mx,my);
fprintf('Field nodes                     : %d\n',nnode);
fprintf('Degrees of freedom              : %d\n',ndof);
fprintf('Elements / integration cells    : %d\n',nelem);
fprintf('Nodes per element               : %d\n',nen);
fprintf('Gauss points per direction      : %d\n',ng);
fprintf('Domain Gauss-point count        : %d\n',body_gp_count);
fprintf('Natural-boundary GP count       : %d\n',natural_gp_count);
fprintf('Fine plotting grid              : %d x %d\n',nplot_x,nplot_y);
fprintf('Displacement contour recovery   : direct %s shape functions\n',upper(element_type));
fprintf('Stress contour recovery         : direct B*d_e (raw FEM stress)\n');
fprintf('MLS coordinate/support fields   : N/A for FEM\n');
fprintf('Minimum MLS rcond(A)            : N/A for FEM\n');
fprintf('Minimum element det(J)          : %.3e\n',min_detJ);
fprintf('Minimum NURBS reference det(J)  : %.3e\n\n',minimum_nurbs_detJ);

fprintf('Global algebraic diagnostics\n');
fprintf('  Nonzero entries in Kbc        : %d\n',nnz_Kbc);
fprintf('  Matrix density                : %.3e\n',matrix_density);
fprintf('  rcond(Ksolve)                 : %.3e\n',rcond_Ksolve);
fprintf('  Rank at 1e-12                 : %d / %d\n',rank_1e12,ndof);
fprintf('  Rank at 1e-14                 : %d / %d\n',rank_1e14,ndof);
fprintf('  Algebraic residual            : %.3e\n\n',algebraic_residual);

fprintf('Boundary-load verification\n');
fprintf('  Applied resultant Fx          : %.6e N\n',applied_resultant(1));
fprintf('  Applied resultant Fy          : %.6e N\n',applied_resultant(2));
fprintf('  Relative resultant error      : %.3e\n\n',resultant_rel_error);

fprintf('Displacement and stress errors\n');
fprintf('  Relative L2 error in u        : %.3e\n',rel_L2_u);
fprintf('  Relative L2 error in v        : %.3e\n',rel_L2_v);
fprintf('  Maximum |u-u_exact|           : %.3e m\n',max_abs_u);
fprintf('  Maximum |v-v_exact|           : %.3e m\n',max_abs_v);
fprintf('  Relative L2 stress error      : %.3e\n',rel_L2_stress);
fprintf('  Energy error norm             : %.3e sqrt(J)\n',energy_error_norm);
fprintf('  Relative energy error         : %.3e\n\n',relative_energy_error);

fprintf('Tip-centre displacement at (L,0)\n');
fprintf('  v_tip numerical               : %.6e m\n',tip_v_num);
fprintf('  v_tip exact                   : %.6e m\n',tip_v_exact);
fprintf('  Relative tip error            : %.3e\n\n',tip_rel_error);

fprintf('Timing\n');
fprintf('  Assembly time                 : %.4f s\n',assembly_time);
fprintf('  Solve time                    : %.4f s\n',solve_time);
fprintf('  Recovery/error time           : %.4f s\n',recovery_time);
fprintf('  Core time                     : %.4f s\n\n',core_time);

%% ========================================================================
%  14. VISUALISATION
% ========================================================================
outline_color = [0.20 0.20 0.20];
axis_fontsize = 16;
colorbar_fontsize = 16;
%% Displacement colorbar settings

disp_clim = [-2e-6, 2e-6;    % Displacement u
             -9e-6, 0];      % Displacement v

disp_ticks = {-2e-6:1e-6:2e-6, ...
              -9e-6:3e-6:0};

%% 14.1 Smooth displacement contours
figure('Color','w','Name','FEM displacement contours');
subplot(1,2,1)
surf(x_plot,y_plot,zeros(size(x_plot)),u_plot, ...
     'EdgeColor','none','FaceColor','interp');
view(2); hold on
Plot_RectangleBoundary(L,H,outline_color,0.85);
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


subplot(1,2,2)
surf(x_plot,y_plot,zeros(size(x_plot)),v_plot, ...
     'EdgeColor','none','FaceColor','interp');
view(2); hold on
Plot_RectangleBoundary(L,H,outline_color,0.85);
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


%% 14.2 Averaged FEM stress contours

[sxx_smooth,syy_smooth,txy_smooth] = ...
    Recover_AveragedStresses(L,H,mx,my,x_plot,y_plot, ...
    node_xy,element_node,element_type,Cm,Ucoef,Vcoef);

figure('Color','w','Name','FEM averaged stress contours');

stress_titles = {'\sigma_{xx} [Pa]', ...
                 '\sigma_{yy} [Pa]', ...
                 '\tau_{xy} [Pa]'};

stress_fine = {sxx_smooth,syy_smooth,txy_smooth};

%% Common colorbar limits

stress_clim = [-2000,2000;
               -150,150;
               -400,100];

stress_ticks = {-2000:2000:2000, ...
                -100:100:100, ...
                -400:200:150};

colorbar_fontsize = 16;
label_fontsize    = 16;
title_fontsize    = 16;

%% Plot stress contours

for ks = 1:3

    subplot(1,3,ks)

    surf(x_plot,y_plot,zeros(size(x_plot)), ...
         stress_fine{ks}, ...
         'EdgeColor','none', ...
         'FaceColor','interp');

    view(2);
    hold on;

    Plot_RectangleBoundary(L,H,outline_color,0.85);

    axis equal tight;
    box on;
    grid off;

xlim([0 48]);
ylim([-6 6]);

xticks(0:10:48);
yticks(-6:6:6);

set(gca,'FontSize',16);

    xlabel('x [m]','FontSize',label_fontsize);
    ylabel('y [m]','FontSize',label_fontsize);

    title(stress_titles{ks},'FontSize',title_fontsize);

    colormap(gca,jet(256));

    clim(stress_clim(ks,:));

    cb = colorbar;
    cb.FontSize = colorbar_fontsize;
    cb.Ticks = stress_ticks{ks};

end

%% Minimum and maximum stress comparison

stress_raw = {sxx_plot,syy_plot,txy_plot};

stress_avg = {sxx_smooth,syy_smooth,txy_smooth};

stress_names = {'Sigma XX','Sigma YY','Tau XY'};


%% 14.3 Deformed FEM mesh
maximum_displacement = max(sqrt(U.^2+V.^2));
if maximum_displacement > 0
    deformation_scale = 0.15*max(L,H)/maximum_displacement;
else
    deformation_scale = 1;
end
deformed_xy = node_xy+deformation_scale*[U,V];

figure('Color','w','Name','FEM deformed mesh'); hold on
Plot_FEMMesh(node_xy,element_node,element_type,[0.70 0.70 0.70],'--',0.80);
Plot_FEMMesh(deformed_xy,element_node,element_type,[0.05 0.30 0.75],'-',1.15);
plot(node_xy(:,1),node_xy(:,2),'o','MarkerSize',3.5, ...
     'MarkerFaceColor','w','MarkerEdgeColor',[0.45 0.45 0.45]);
plot(deformed_xy(:,1),deformed_xy(:,2),'o','MarkerSize',3.5, ...
     'MarkerFaceColor',[0.05 0.30 0.75],'MarkerEdgeColor',[0.05 0.30 0.75]);
axis equal; box on; grid off
xlabel('x [m]'); ylabel('y [m]');
title({sprintf('FEM-%s: deformed mesh',upper(element_type)), ...
       sprintf('Displacement amplification = %.3g',deformation_scale)});
h1 = plot(nan,nan,'--','Color',[0.70 0.70 0.70]);
h2 = plot(nan,nan,'-','Color',[0.05 0.30 0.75]);
h3 = plot(nan,nan,'o','MarkerFaceColor','w','MarkerEdgeColor',[0.45 0.45 0.45]);
h4 = plot(nan,nan,'o','MarkerFaceColor',[0.05 0.30 0.75], ...
          'MarkerEdgeColor',[0.05 0.30 0.75]);
legend([h1,h2,h3,h4],{'Undeformed FEM mesh','Deformed FEM mesh', ...
       'Original FEM nodes','Displaced FEM nodes'},'Location','best');

%% 14.4 Element background, Gauss points and NURBS reference geometry
figure('Color','w','Name','FEM integration background overlay'); hold on
Plot_FEMMesh(node_xy,element_node,element_type,[0.20 0.45 0.80],'-',0.75);
Plot_ElementGaussPoints(node_xy,element_node,element_type,gp);
plot(node_xy(:,1),node_xy(:,2),'o','MarkerSize',5, ...
     'MarkerFaceColor',[0.90 0.20 0.20],'MarkerEdgeColor','k','LineWidth',0.5);
Plot_NURBSReference(nurbs);
axis equal tight; box on; grid off
xlabel('x [m]'); ylabel('y [m]');
title(sprintf('FEM-%s integration background: %d elements, %d nodes, %d x %d GP', ...
      upper(element_type),nelem,nnode,ng,ng));
h_elem = plot(nan,nan,'-','Color',[0.20 0.45 0.80],'LineWidth',0.8);
h_gp = plot(nan,nan,'.','Color',[0.10 0.10 0.10],'MarkerSize',8);
h_node = plot(nan,nan,'o','MarkerFaceColor',[0.90 0.20 0.20],'MarkerEdgeColor','k');
h_net = plot(nan,nan,'-','Color',[0.62 0.62 0.62]);
h_cp = plot(nan,nan,'s','MarkerFaceColor','none','MarkerEdgeColor',[0.62 0.62 0.62]);
legend([h_elem,h_gp,h_node,h_net,h_cp], ...
       {'Element boundary','Gauss point','FEM node', ...
        'NURBS reference control net','NURBS reference control point'}, ...
       'Location','southoutside','NumColumns',3);

%% 14.5 Boundary-condition schematic
Plot_BoundaryConditions(L,H,P,I,node_xy,left_nodes,u_node_exact,v_node_exact);

%% ========================================================================
%  LOCAL FUNCTIONS
% ========================================================================
function [node_xy,element_node] = Create_RectangleMesh(L,H,mx,my,~)
% Structured Q4 mesh; formulation fixed for this standalone file.
[xg,yg]=meshgrid(linspace(0,L,mx+1),linspace(-H/2,H/2,my+1));
node_xy=[xg(:),yg(:)];
id=reshape(1:(mx+1)*(my+1),my+1,mx+1);
element_node=zeros(mx*my,4); e=0;
for ey=1:my
    for ex=1:mx
        e=e+1;
        element_node(e,:)=[id(ey,ex),id(ey,ex+1), ...
            id(ey+1,ex+1),id(ey+1,ex)];
    end
end
end

function [N,dNdxi,dNdeta] = FEM_ShapeFunction(~,xi,eta)
% Bilinear Q4 interpolation fixed for this standalone file.
N=0.25*[(1-xi)*(1-eta),(1+xi)*(1-eta), ...
    (1+xi)*(1+eta),(1-xi)*(1+eta)];
dNdxi=0.25*[-(1-eta),(1-eta),(1+eta),-(1+eta)];
dNdeta=0.25*[-(1-xi),-(1+xi),(1+xi),(1-xi)];
end

function [gp,gw] = Gauss_Legendre(ng)
% Gauss-Legendre quadrature on [-1,1], 1 <= ng <= 9.
if ~isscalar(ng) || ng ~= round(ng) || ng < 1 || ng > 9
    error('ng must be an integer between 1 and 9.');
end
if ng == 1
    gp = 0; gw = 2; return
end
k = (1:ng-1)';
beta = k./sqrt(4*k.^2-1);
Jg = diag(beta,1)+diag(beta,-1);
[V,Dg] = eig(Jg);
[gp,id] = sort(diag(Dg));
V = V(:,id);
gw = 2*(V(1,:)'.^2);
end

function [out,min_detJ] = Integrated_ErrorMeasures(varargin)
% Wrapper retaining a scalar minimum-Jacobian output.
out = Integrated_ErrorMeasures_Core(varargin{:});
min_detJ = out.min_detJ;
end

function out = Integrated_ErrorMeasures_Core(node_xy,element_node,element_type, ...
    gp,gw,Cm,Ucoef,Vcoef,E,nu,L,H,I,P,t)
out.eu=0; out.nu=0; out.ev=0; out.nv=0;
out.es=0; out.ns=0; out.ee=0; out.ne=0;
out.min_detJ = inf;
for e = 1:size(element_node,1)
    conn = element_node(e,:);
    xe = node_xy(conn,1); ye = node_xy(conn,2);
    Ue = Ucoef(conn); Ve = Vcoef(conn);
    for ig = 1:numel(gp)
        for jg = 1:numel(gp)
            [N,dNdxi,dNdeta] = FEM_ShapeFunction(element_type,gp(ig),gp(jg));
            J = [dNdxi*xe,dNdxi*ye;dNdeta*xe,dNdeta*ye];
            detJ = det(J); out.min_detJ = min(out.min_detJ,detJ);
            dNxy = J\[dNdxi;dNdeta];
            x = N*xe; y = N*ye;
            un = N*Ue; vn = N*Ve;
            strain_n = [dNxy(1,:)*Ue;dNxy(2,:)*Ve; ...
                        dNxy(2,:)*Ue+dNxy(1,:)*Ve];
            stress_n = Cm*strain_n;
            [ue,ve,stress_e] = Exact_CantileverBeam(x,y,E,nu,L,H,I,P);
            stress_e = stress_e(:); strain_e = Cm\stress_e;
            W = gw(ig)*gw(jg)*detJ*t;
            out.eu=out.eu+(un-ue)^2*W; out.nu=out.nu+ue^2*W;
            out.ev=out.ev+(vn-ve)^2*W; out.nv=out.nv+ve^2*W;
            out.es=out.es+sum((stress_n-stress_e).^2)*W;
            out.ns=out.ns+sum(stress_e.^2)*W;
            de=strain_n-strain_e;
            out.ee=out.ee+de'*Cm*de*W;
            out.ne=out.ne+strain_e'*Cm*strain_e*W;
        end
    end
end
end

function [x_plot,y_plot,u_plot,v_plot,sxx_plot,syy_plot,txy_plot] = ...
    Recover_ContinuousFields(L,H,mx,my,npx,npy,node_xy,element_node, ...
    element_type,Cm,Ucoef,Vcoef)
% Displacement uses N*d_e; raw stress uses C*B*d_e at each plotting point.

[x_plot,y_plot] = meshgrid(linspace(0,L,npx),linspace(-H/2,H/2,npy));
u_plot=zeros(npy,npx); v_plot=zeros(npy,npx);
sxx_plot=zeros(npy,npx); syy_plot=zeros(npy,npx); txy_plot=zeros(npy,npx);
for iy = 1:npy
    for ix = 1:npx
        [e,xi,eta] = Find_ElementNaturalCoordinate( ...
            x_plot(iy,ix),y_plot(iy,ix),L,H,mx,my,element_type);
        conn = element_node(e,:);
        xe=node_xy(conn,1); ye=node_xy(conn,2);
        Ue=Ucoef(conn); Ve=Vcoef(conn);
        [N,dNdxi,dNdeta] = FEM_ShapeFunction(element_type,xi,eta);
        J=[dNdxi*xe,dNdxi*ye;dNdeta*xe,dNdeta*ye];
        dNxy=J\[dNdxi;dNdeta];
        u_plot(iy,ix)=N*Ue;
        v_plot(iy,ix)=N*Ve;
        strain=[dNxy(1,:)*Ue;dNxy(2,:)*Ve; ...
                dNxy(2,:)*Ue+dNxy(1,:)*Ve];
        stress=Cm*strain;
        sxx_plot(iy,ix)=stress(1);
        syy_plot(iy,ix)=stress(2);
        txy_plot(iy,ix)=stress(3);
    end
end
end

function [sxx_smooth,syy_smooth,txy_smooth] = ...
    Recover_AveragedStresses(L,H,mx,my,x_plot,y_plot, ...
    node_xy,element_node,element_type,Cm,Ucoef,Vcoef)

%% Step 1: Initialise nodal stress storage

nnode = size(node_xy,1);
nelem = size(element_node,1);

stress_sum   = zeros(nnode,3);
stress_count = zeros(nnode,1);

natural_nodes = [-1,-1;
                  1,-1;
                  1, 1;
                 -1, 1];

%% Step 2: Evaluate stresses at element corner nodes

for e = 1:nelem

    conn = element_node(e,:);

    xe = node_xy(conn,1);
    ye = node_xy(conn,2);

    Ue = Ucoef(conn);
    Ve = Vcoef(conn);

    for k = 1:4

        xi  = natural_nodes(k,1);
        eta = natural_nodes(k,2);

        [~,dNdxi,dNdeta] = ...
            FEM_ShapeFunction(element_type,xi,eta);

        J = [dNdxi*xe, dNdxi*ye;
             dNdeta*xe,dNdeta*ye];

        dNxy = J\[dNdxi;dNdeta];

        strain = [dNxy(1,:)*Ue;
                  dNxy(2,:)*Ve;
                  dNxy(2,:)*Ue+dNxy(1,:)*Ve];

        stress = Cm*strain;

        id = conn(k);

        stress_sum(id,:) = ...
            stress_sum(id,:) + stress.';

        stress_count(id) = stress_count(id) + 1;

    end

end

%% Step 3: Average stresses at shared nodes

stress_avg = stress_sum ./ stress_count;

%% Step 4: Interpolate averaged nodal stresses

[npy,npx] = size(x_plot);

sxx_smooth = zeros(npy,npx);
syy_smooth = zeros(npy,npx);
txy_smooth = zeros(npy,npx);

for iy = 1:npy

    for ix = 1:npx

        [e,xi,eta] = Find_ElementNaturalCoordinate( ...
            x_plot(iy,ix),y_plot(iy,ix), ...
            L,H,mx,my,element_type);

        conn = element_node(e,:);

        N = FEM_ShapeFunction(element_type,xi,eta);

        stress_plot = N*stress_avg(conn,:);

        sxx_smooth(iy,ix) = stress_plot(1);
        syy_smooth(iy,ix) = stress_plot(2);
        txy_smooth(iy,ix) = stress_plot(3);

    end

end

end


function [e,xi,eta] = Find_ElementNaturalCoordinate(x,y,L,H,mx,my,~)
% Locate a point in the structured rectangular mesh.
hx=L/mx; hy=H/my;
ex=min(max(floor(x/hx)+1,1),mx);
ey=min(max(floor((y+H/2)/hy)+1,1),my);
e=(ey-1)*mx+ex;
x0=(ex-1)*hx; y0=-H/2+(ey-1)*hy;
xi=2*(x-x0)/hx-1; eta=2*(y-y0)/hy-1;
xi=min(max(xi,-1),1); eta=min(max(eta,-1),1);
end

function [u,v,stress] = Exact_CantileverBeam(x,y,E,nu,L,H,I,P)
% Analytical Timoshenko cantilever plane-stress solution.
u = P.*y./(6*E*I).*((6*L-3*x).*x+(2+nu).*(y.^2-H^2/4));
v = -P./(6*E*I).*(3*nu.*y.^2.*(L-x)+ ...
    (4+5*nu)*H^2.*x/4+(3*L-x).*x.^2);
sxx=P.*(L-x).*y/I;
syy=zeros(size(x));
txy=-P/(2*I).*(H^2/4-y.^2);
stress=[sxx(:),syy(:),txy(:)];
end

function Plot_FEMMesh(xy,element_node,~,color,style,width)
% Q4 edges are evaluated using their fixed bilinear interpolation.
ns=2; svec=linspace(-1,1,ns);
for e=1:size(element_node,1)
    conn=element_node(e,:); xe=xy(conn,1); ye=xy(conn,2);
    for side=1:4
        xedge=zeros(size(svec)); yedge=xedge;
        for k=1:numel(svec)
            s=svec(k);
            switch side
                case 1, xi=s;  eta=-1;
                case 2, xi=1;  eta=s;
                case 3, xi=s;  eta=1;
                case 4, xi=-1; eta=s;
            end
            N=FEM_ShapeFunction([],xi,eta);
            xedge(k)=N*xe; yedge(k)=N*ye;
        end
        plot(xedge,yedge,style,'Color',color,'LineWidth',width, ...
            'HandleVisibility','off'); hold on
    end
end
end

function Plot_ElementGaussPoints(node_xy,element_node,element_type,gp)
for e=1:size(element_node,1)
    conn=element_node(e,:); xe=node_xy(conn,1); ye=node_xy(conn,2);
    for ig=1:numel(gp)
        for jg=1:numel(gp)
            [N,~,~]=FEM_ShapeFunction(element_type,gp(ig),gp(jg));
            plot(N*xe,N*ye,'.','Color',[0.10 0.10 0.10], ...
                 'MarkerSize',7,'HandleVisibility','off');
        end
    end
end
end

function Plot_RectangleBoundary(L,H,color,width)
plot([0,L,L,0,0],[-H/2,-H/2,H/2,H/2,-H/2],'-', ...
     'Color',color,'LineWidth',width,'HandleVisibility','off');
end

function Plot_NURBSReference(nurbs)
B=nurbs.Bcp;
plot(B([1,2,4,3,1],1),B([1,2,4,3,1],2),'-','Color',[0.62 0.62 0.62], ...
     'LineWidth',0.8,'HandleVisibility','off');
plot(B(:,1),B(:,2),'s','MarkerSize',8,'MarkerFaceColor','none', ...
     'MarkerEdgeColor',[0.62 0.62 0.62],'HandleVisibility','off');
Plot_RectangleBoundary(max(B(:,1)),max(B(:,2))-min(B(:,2)),[0 0 0],1.0);
end

function Plot_BoundaryConditions(L,H,P,I,node_xy,left_nodes,u_exact,v_exact)
figure('Color','w','Name','FEM boundary conditions'); hold on
Plot_RectangleBoundary(L,H,[0 0 0],0.9);
plot(node_xy(left_nodes,1),node_xy(left_nodes,2),'s','MarkerSize',6, ...
     'MarkerFaceColor',[0.15 0.40 0.85],'MarkerEdgeColor','k');
left_disp=[u_exact(left_nodes),v_exact(left_nodes)];
disp_max=max(sqrt(sum(left_disp.^2,2)));
if disp_max>eps
    scale=0.12*H/disp_max;
    quiver(node_xy(left_nodes,1),node_xy(left_nodes,2), ...
           scale*left_disp(:,1),scale*left_disp(:,2),0, ...
           'Color',[0.15 0.40 0.85],'LineWidth',1,'MaxHeadSize',0.6);
end
plot([0,L],[-H/2,-H/2],'--','Color',[0.20 0.60 0.25],'LineWidth',1);
plot([0,L],[H/2,H/2],'--','Color',[0.20 0.60 0.25],'LineWidth',1);
DrawTipTraction(L,H,P,I);
axis equal; box on; grid off
xlim([-0.12*L,1.25*L]); ylim([-0.85*H,0.85*H]);
xlabel('x [m]'); ylabel('y [m]');
title('Timoshenko cantilever benchmark: boundary conditions');
h1=plot(nan,nan,'s','MarkerFaceColor',[0.15 0.40 0.85],'MarkerEdgeColor','k');
h2=quiver(nan,nan,nan,nan,0,'Color',[0.80 0.10 0.10]);
h3=plot(nan,nan,'--','Color',[0.20 0.60 0.25]);
legend([h1,h2,h3],{'Prescribed displacement','Prescribed parabolic traction', ...
       'Traction-free boundary'},'Location','southoutside','Orientation','horizontal');
end

function DrawTipTraction(L,H,P,I)
yq=linspace(-0.45*H,0.45*H,9);
traction_y=-P/(2*I)*(H^2/4-yq.^2);
displayed_length=0.18*H*traction_y/max(abs(traction_y));
quiver(L*ones(size(yq)),yq,zeros(size(yq)),displayed_length,0, ...
       'Color',[0.85 0.10 0.10],'LineWidth',1.25,'MaxHeadSize',0.7);
end

function StableClim(cdata,stress_scale,rel_tol)
cmin=min(cdata); cmax=max(cdata); cmean=mean(cdata);
range_tol=rel_tol*max(stress_scale,1e-12);
if max(abs(cdata))<=range_tol
    clim([-stress_scale,stress_scale]);
elseif (cmax-cmin)<=1e-8*max(max(abs(cdata)),1e-12)
    range_tol=1e-8*max(max(abs(cdata)),1e-12);
    clim(cmean+[-range_tol,range_tol]);
end
end
