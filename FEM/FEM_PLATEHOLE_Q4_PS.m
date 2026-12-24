% ========================================================================
% File    : FEM_PLATEHOLE_Q4_PS.m
% Project : Common 2D Plane-Stress Benchmark and Cross-Validation Suite
% Method  : Conventional isoparametric finite element method (FEM)
% Element : Q4 plane-stress element (fixed standalone)
% Case    : EXACT 2-PATCH PLATE-WITH-CIRCULAR-HOLE KIRSCH BENCHMARK
%
% Exact reference geometry:
%   Two rational NURBS patches represent a quarter square plate containing
%   an exact quarter-circular hole. The patches share the diagonal x=y.
%
% Recovery:
%   displacement = N*d_e; stress = C*B*d_e using Q4 functions.
% ========================================================================

clc; clear; close all;

%% 1. Material, geometry and benchmark data
benchmark_case='KIRSCH';
if strcmp(benchmark_case,'KIRSCH')
    E=1.0e5; nu=0.25; t=1.0; Tinf=1.0e3;
else
    E=210e9; nu=0.30; t=0.01; Tinf=1.0;
end
Cm=(E/(1-nu^2))*[1,nu,0;nu,1,0;0,0,(1-nu)/2];
a=0.4;                          % circular-hole radius [m]
L=1.0;                          % outer quarter-square dimension [m]

%% === insert element number =====
mr=20; mt=20;                     % radial x angular divisions per patch
nplot_r=61; nplot_t=61;

%% Contour appearance settings

axis_fontsize = 18;

% Displacement colorbar limits [m]
disp_clim = [ 0.000, 0.015;     % Displacement u
             -0.005, 0.000];    % Displacement v

% Stress colorbar limits [Pa]
stress_clim = [-1000, 3100;     % Stress XX
               -1200, 1200;     % Stress YY
               -1000, 1000];    % Shear stress XY


eps_x=1.0e-3; eps_y=0.5e-3; gam_xy=1.0e-3;

element_type='Q4'; nen=4; ng=2;
interpolation_description='bilinear isoparametric';
case_label='EXACT 2-PATCH PLATE-WITH-CIRCULAR-HOLE KIRSCH BENCHMARK';
[gp,gw]=Gauss_Legendre(ng);

if strcmp(benchmark_case,'CONSTANT_STRAIN')
    exact_strain=[eps_x;eps_y;0]; stress_const=Cm*exact_strain;
elseif strcmp(benchmark_case,'PURE_SHEAR')
    exact_strain=[0;0;gam_xy]; stress_const=Cm*exact_strain;
else
    exact_strain=[NaN;NaN;NaN]; stress_const=[NaN;NaN;NaN];
end

% Each patch has degree (1,2), six control points and angular weights
% [1,cos(pi/8),1]. Patch 1 covers 0--45 degrees; patch 2 covers 45--90.
nurbs_degree=[1,2]; control_points_per_patch=6;

%% 2. Two-patch conforming FEM discretisation
[node_data,node_xy,element_node,element_patch,element_ij,boundary_edges, ...
 interface_pairs]=Create_TwoPatchMesh(a,L,mr,mt,element_type);
nnode=size(node_xy,1); nelem=size(element_node,1); ndof=2*nnode;
interface_nodes=unique(interface_pairs(:));
interface_merge_error=max(hypot(node_xy(interface_pairs(:,1),1)-node_xy(interface_pairs(:,2),1), ...
    node_xy(interface_pairs(:,1),2)-node_xy(interface_pairs(:,2),2)));

[u_exact_node,v_exact_node]=ExactDisplacement(node_xy(:,1),node_xy(:,2), ...
    Cm,E,nu,a,Tinf,benchmark_case,eps_x,eps_y,gam_xy);

%% 3. Domain stiffness assembly
assembly_clock=tic;
K=sparse(ndof,ndof); F=zeros(ndof,1);
min_detJ=inf; domain_gp_count=0; fem_area=0;
for e=1:nelem
    conn=element_node(e,:); xe=node_xy(conn,1); ye=node_xy(conn,2);
    Ke=zeros(2*nen);
    for ig=1:ng
        for jg=1:ng
            [~,dNdxi,dNdeta]=FEM_ShapeFunction(gp(ig),gp(jg));
            J=[dNdxi*xe,dNdxi*ye;dNdeta*xe,dNdeta*ye];
            detJ=det(J); min_detJ=min(min_detJ,detJ);
            if detJ<=0,error('Non-positive Jacobian in element %d.',e);end
            dNxy=J\[dNdxi;dNdeta];
            B=[dNxy(1,:),zeros(1,nen);zeros(1,nen),dNxy(2,:); ...
               dNxy(2,:),dNxy(1,:)];
            W=gw(ig)*gw(jg)*detJ*t;
            Ke=Ke+B'*Cm*B*W;
            fem_area=fem_area+gw(ig)*gw(jg)*detJ;
            domain_gp_count=domain_gp_count+1;
        end
    end
    edof=[conn,nnode+conn]; K(edof,edof)=K(edof,edof)+Ke;
end

%% 4. Exact boundary tractions
% Boundary IDs: 1 bottom symmetry line, 2 right outer edge,
% 3 top outer edge, 4 left symmetry line, 5 circular hole.
if strcmp(benchmark_case,'KIRSCH')
    natural_ids=[2,3];           % hole is exactly traction-free
else
    natural_ids=[2,3,4,5];      % bottom is the essential patch-test edge
end
applied_resultant=zeros(2,1); applied_moment=0; natural_gp_count=0;
for ib=1:size(boundary_edges,1)
    e=boundary_edges(ib,1); side=boundary_edges(ib,2); bid=boundary_edges(ib,3);
    if ~ismember(bid,natural_ids),continue,end
    conn=element_node(e,:); xe=node_xy(conn,1); ye=node_xy(conn,2);
    for ig=1:ng
        [xi,eta,tangent_direction]=Edge_NaturalCoordinate(side,gp(ig));
        [N,dNdxi,dNdeta]=FEM_ShapeFunction(xi,eta);
        if tangent_direction==1
            dxds=dNdxi*xe; dyds=dNdxi*ye;
        else
            dxds=dNdeta*xe; dyds=dNdeta*ye;
        end
        jac_edge=hypot(dxds,dyds);
        if side==1 || side==2
            normal=[dyds;-dxds]/jac_edge;
        else
            normal=[-dyds;dxds]/jac_edge;
        end
        x=N*xe; y=N*ye;
        traction=ExactTraction(x,y,normal,Cm,E,nu,a,Tinf,benchmark_case, ...
            eps_x,eps_y,gam_xy);
        dline=jac_edge*gw(ig)*t;
        F(conn)=F(conn)+N'*traction(1)*dline;
        F(nnode+conn)=F(nnode+conn)+N'*traction(2)*dline;
        applied_resultant=applied_resultant+traction*dline;
        applied_moment=applied_moment+(x*traction(2)-y*traction(1))*dline;
        natural_gp_count=natural_gp_count+1;
    end
end
assembly_time=toc(assembly_clock);

if strcmp(benchmark_case,'KIRSCH')
    [expected_resultant,expected_moment]=ReferenceOuterResultant( ...
        a,L,t,Cm,E,nu,Tinf,benchmark_case,eps_x,eps_y,gam_xy);
else
    expected_resultant=t*(L-a)*[stress_const(3);stress_const(2)];
    % Moment of the resultant omitted from the bottom essential edge.
    expected_moment=t*integral(@(x) x*stress_const(2),a,L,'AbsTol',1e-13);
end
resultant_rel_error=norm(applied_resultant-expected_resultant)/ ...
    max(norm(expected_resultant),eps);
moment_scale=max([norm(expected_resultant)*L,abs(expected_moment),eps]);
moment_rel_error=abs(applied_moment-expected_moment)/moment_scale;

%% 5. Essential boundary conditions
tol=1e-11;
bottom_nodes=find(abs(node_xy(:,2))<tol & node_xy(:,1)>=a-tol);
left_nodes=find(abs(node_xy(:,1))<tol & node_xy(:,2)>=a-tol);
if strcmp(benchmark_case,'KIRSCH')
    fixed_dof=[nnode+bottom_nodes;left_nodes];
    fixed_value=zeros(size(fixed_dof));
else
    fixed_dof=[bottom_nodes;nnode+bottom_nodes];
    fixed_value=[u_exact_node(bottom_nodes);v_exact_node(bottom_nodes)];
end
[fixed_dof,ia]=unique(fixed_dof,'stable'); fixed_value=fixed_value(ia);

Kbc=K; Fbc=F-Kbc(:,fixed_dof)*fixed_value;
Kbc(:,fixed_dof)=0; Kbc(fixed_dof,:)=0;
Kbc(sub2ind([ndof,ndof],fixed_dof,fixed_dof))=1;
Fbc(fixed_dof)=fixed_value;

%% 6. Scaled solution and algebraic diagnostics
row_scale=full(max(abs(Kbc),[],2));
if any(row_scale==0),error('Zero row detected in Kbc.');end
Ksolve=spdiags(1./row_scale,0,ndof,ndof)*Kbc; Fsolve=Fbc./row_scale;
Ksolve_full=full(Ksolve); rcond_Ksolve=rcond(Ksolve_full);
svals=svd(Ksolve_full); rank_1e12=sum(svals>1e-12*svals(1));
rank_1e14=sum(svals>1e-14*svals(1));
solve_clock=tic; Uglobal=Ksolve\Fsolve; solve_time=toc(solve_clock);
algebraic_residual=norm(Ksolve*Uglobal-Fsolve)/max(norm(Fsolve),eps);
Ucoef=Uglobal(1:nnode); Vcoef=Uglobal(nnode+1:end);

reaction=K*Uglobal-F;
reaction_resultant=[sum(reaction(1:nnode));sum(reaction(nnode+1:end))];
reaction_moment=sum(node_xy(:,1).*reaction(nnode+1:end)-node_xy(:,2).*reaction(1:nnode));
equilibrium_error=norm(applied_resultant+reaction_resultant)/ ...
    max(norm(applied_resultant),eps);
moment_equilibrium_error=abs(applied_moment+reaction_moment)/ ...
    max([abs(applied_moment),norm(applied_resultant)*L,eps]);

%% 7. Direct recovery, error norms and geometry checks
recovery_clock=tic;
err=Integrated_ErrorMeasures(node_xy,element_node,gp,gw,Cm,Ucoef,Vcoef, ...
    E,nu,a,Tinf,benchmark_case,eps_x,eps_y,gam_xy,t);

rel_L2_u=sqrt(err.eu/max(err.nu,eps)); rel_L2_v=sqrt(err.ev/max(err.nv,eps));
rel_L2_stress=sqrt(err.es/max(err.ns,eps));
energy_error_norm=sqrt(max(err.ee,0)); relative_energy_error=sqrt(err.ee/max(err.ne,eps));
max_abs_u=max(abs(Ucoef-u_exact_node)); max_abs_v=max(abs(Vcoef-v_exact_node));

[field_patch,stress_range]=Recover_ContinuousFields(a,L,mr,mt,nplot_r,nplot_t, ...
    node_xy,element_node,element_patch,element_ij,Cm,Ucoef,Vcoef);
[minimum_nurbs_detJ,maximum_fem_hole_error,interface_geometry_error]= ...
    GeometryDiagnostics(a,L,mr,mt,node_xy,element_node,element_patch,element_ij,gp);
exact_area=L^2-pi*a^2/4; relative_area_error=abs(fem_area-exact_area)/exact_area;

[relative_interface_traction_jump,maximum_interface_traction_jump]= ...
    InterfaceTractionJump(node_xy,element_node,element_patch,element_ij,Cm, ...
    Ucoef,Vcoef,mr,mt,gp,gw,Tinf);
[relative_hole_traction,maximum_hole_traction]=HoleTractionCheck( ...
    node_xy,element_node,boundary_edges,Cm,Ucoef,Vcoef,gp,gw,Tinf);

probe=KirschProbe(node_xy,element_node,element_patch,element_ij,Cm,Ucoef,Vcoef, ...
    a,mr,mt,Tinf,benchmark_case);
recovery_time=toc(recovery_clock); core_time=assembly_time+solve_time+recovery_time;


%% Pointwise displacement benchmarks

% Point A: hole boundary, theta = 0 deg -> (a,0)
[~,id_A] = min((node_xy(:,1)-a).^2 + node_xy(:,2).^2);

u_num_A   = Ucoef(id_A);
u_exact_A = u_exact_node(id_A);
v_num_A = Vcoef(id_A);
v_exact_A = v_exact_node(id_A);

% Point B: hole boundary, theta = 90 deg -> (0,a)
[~,id_B] = min(node_xy(:,1).^2 + (node_xy(:,2)-a).^2);

u_num_B   = Ucoef(id_B);
u_exact_B = u_exact_node(id_B);
v_num_B   = Vcoef(id_B);
v_exact_B = v_exact_node(id_B);


%% 8. Summary and automatic verification
nnz_Kbc=nnz(Kbc); matrix_density=nnz_Kbc/ndof^2;
patch_tolerance=1e-10;
patch_pass=max([rel_L2_u,rel_L2_v,rel_L2_stress,resultant_rel_error, ...
    equilibrium_error,relative_interface_traction_jump])<patch_tolerance;

fprintf('\n============================================================\n');
fprintf(' FEM PLANE-STRESS: %s\n',case_label);
fprintf('============================================================\n');
fprintf('Finite element type             : %s\n',element_type);
fprintf('Interpolation                   : %s\n',interpolation_description);
fprintf('Reference geometry              : exact 2-patch NURBS plate with circular hole\n');
fprintf('Computational geometry          : isoparametric %s approximation\n',element_type);
fprintf('NURBS degree per patch (p,q)    : (%d,%d)\n',nurbs_degree(1),nurbs_degree(2));
fprintf('NURBS control points per patch  : %d\n',control_points_per_patch);
fprintf('Number of NURBS patches         : 2\n');
fprintf('Hole radius / outer dimension   : %.3f / %.3f m\n',a,L);
fprintf('Element divisions per patch     : %d radial x %d angular\n',mr,mt);
fprintf('Field nodes                     : %d\n',nnode);
fprintf('Degrees of freedom              : %d\n',ndof);
fprintf('Elements / integration cells    : %d\n',nelem);
fprintf('Nodes per element               : %d\n',nen);
fprintf('Merged interface nodes          : %d\n',numel(interface_nodes));
fprintf('Gauss points per direction      : %d\n',ng);
fprintf('Domain Gauss-point count        : %d\n',domain_gp_count);
fprintf('Natural-boundary GP count       : %d\n',natural_gp_count);
fprintf('Fine plotting grid per patch    : %d x %d\n',nplot_r,nplot_t);
fprintf('Displacement recovery           : direct %s shape functions, N*d_e\n',element_type);
fprintf('Stress recovery                 : direct %s derivatives, C*B*d_e\n',element_type);
fprintf('Minimum element det(J)          : %.3e\n',min_detJ);
fprintf('Minimum exact-NURBS det(J_ab)   : %.3e\n\n',minimum_nurbs_detJ);

fprintf('Geometry and interface verification\n');
fprintf('  Exact physical area           : %.12e m^2\n',exact_area);
fprintf('  Integrated FEM area           : %.12e m^2\n',fem_area);
fprintf('  Relative FEM area error       : %.3e\n',relative_area_error);
fprintf('  Maximum FEM hole-radius error : %.3e m\n',maximum_fem_hole_error);
fprintf('  Interface merge error         : %.3e m\n',interface_merge_error);
fprintf('  Interface geometry error      : %.3e m\n\n',interface_geometry_error);

fprintf('Global algebraic diagnostics\n');
fprintf('  Nonzero entries in Kbc        : %d\n',nnz_Kbc);
fprintf('  Matrix density                : %.3e\n',matrix_density);
fprintf('  rcond(Ksolve)                 : %.3e\n',rcond_Ksolve);
fprintf('  Rank at 1e-12                 : %d / %d\n',rank_1e12,ndof);
fprintf('  Rank at 1e-14                 : %d / %d\n',rank_1e14,ndof);
fprintf('  Algebraic residual            : %.3e\n\n',algebraic_residual);

fprintf('Boundary-load and equilibrium verification\n');
fprintf('  Applied resultant Fx          : %.6e N\n',applied_resultant(1));
fprintf('  Applied resultant Fy          : %.6e N\n',applied_resultant(2));
fprintf('  Expected resultant Fx         : %.6e N\n',expected_resultant(1));
fprintf('  Expected resultant Fy         : %.6e N\n',expected_resultant(2));
fprintf('  Applied / expected moment     : %.6e / %.6e N m\n',applied_moment,expected_moment);
fprintf('  Relative resultant error      : %.3e\n',resultant_rel_error);
fprintf('  Relative moment error         : %.3e\n',moment_rel_error);
fprintf('  Relative equilibrium error    : %.3e\n',equilibrium_error);
fprintf('  Moment equilibrium error      : %.3e\n\n',moment_equilibrium_error);

fprintf('Displacement, stress and interface errors\n');
fprintf('  Relative L2 error in u        : %.3e\n',rel_L2_u);
fprintf('  Relative L2 error in v        : %.3e\n',rel_L2_v);
fprintf('  Maximum |u-u_exact|           : %.3e m\n',max_abs_u);
fprintf('  Maximum |v-v_exact|           : %.3e m\n',max_abs_v);
fprintf('  Relative L2 stress error      : %.3e\n',rel_L2_stress);
fprintf('  Energy error norm             : %.3e sqrt(J)\n',energy_error_norm);
fprintf('  Relative energy error         : %.3e\n',relative_energy_error);
fprintf('  Relative interface traction jump: %.3e\n',relative_interface_traction_jump);
fprintf('  Maximum interface traction jump : %.3e Pa\n',maximum_interface_traction_jump);
if strcmp(benchmark_case,'KIRSCH')
    fprintf('  Relative traction-free-hole residual: %.3e\n',relative_hole_traction);
    fprintf('  Maximum traction-free-hole residual : %.3e Pa\n\n',maximum_hole_traction);
else
    fprintf('  Relative prescribed-hole traction magnitude: %.3e\n',relative_hole_traction);
    fprintf('  Maximum prescribed-hole traction          : %.3e Pa\n\n',maximum_hole_traction);
end

if strcmp(benchmark_case,'KIRSCH')
    fprintf('Kirsch benchmark parameters and probe\n');
    fprintf('  Remote tensile stress T       : %.6e Pa\n',Tinf);
    fprintf('  Young modulus / Poisson ratio : %.6e Pa / %.3f\n',E,nu);
    fprintf('  sigma_xx at (0,a), numerical  : %.6e Pa\n',probe.sxx_num);
    fprintf('  sigma_xx at (0,a), exact      : %.6e Pa\n',probe.sxx_exact);
    fprintf('  Stress-concentration factor   : %.6f\n',probe.sxx_num/Tinf);
    fprintf('  Relative probe error          : %.3e\n\n',probe.rel_error);
else
    fprintf('Exact constant strain\n');
    fprintf('  epsilon_xx / epsilon_yy       : %.6e / %.6e\n',exact_strain(1),exact_strain(2));
    fprintf('  gamma_xy                      : %.6e\n',exact_strain(3));
    fprintf('Exact constant stress\n');
    fprintf('  sigma_xx / sigma_yy           : %.6e / %.6e Pa\n',stress_const(1),stress_const(2));
    fprintf('  tau_xy                        : %.6e Pa\n\n',stress_const(3));
end

fprintf('Timing');if ~strcmp(benchmark_case,'KIRSCH'),fprintf(' and automatic verification');end;fprintf('\n');
fprintf('  Assembly time                 : %.4f s\n',assembly_time);
fprintf('  Solve time                    : %.4f s\n',solve_time);
fprintf('  Recovery/error time           : %.4f s\n',recovery_time);
fprintf('  Core time                     : %.4f s\n',core_time);
if ~strcmp(benchmark_case,'KIRSCH')
    fprintf('  Patch-test tolerance          : %.1e\n',patch_tolerance);
    fprintf('  PATCH TEST STATUS             : %s\n',ternary(patch_pass,'PASS','FAIL'));
end

%% =========== ADD ON =============================

fprintf('\n  STRESS CONCENTRATION\n');
fprintf('  Peak stress numerical         : %.6e Pa\n',probe.sxx_num);
fprintf('  Peak stress analytical        : %.6e Pa\n',probe.sxx_exact);
fprintf('  Peak stress error             : %.6f %%\n', ...
    100*probe.rel_error);
fprintf('  Kt numerical                  : %.6f\n', ...
    probe.sxx_num/Tinf);
fprintf('  Kt analytical                 : %.6f\n', ...
    probe.sxx_exact/Tinf);

fprintf('\n  POINTWISE DISPLACEMENT BENCHMARK\n');
fprintf('  At hole theta = 0 deg (x=a,y=0)\n');
fprintf('  u numerical                   : %.6e m\n',u_num_A);
fprintf('  u analytical                  : %.6e m\n',u_exact_A);
fprintf('  v numerical                   : %.6e m\n',v_num_A);
fprintf('  v analytical                  : %.6e m\n',v_exact_A);

fprintf('\n  At hole theta = 90 deg (x=0,y=a)\n');
fprintf('  u numerical                   : %.6e m\n',u_num_B);
fprintf('  u analytical                  : %.6e m\n',u_exact_B);
fprintf('  v numerical                   : %.6e m\n',v_num_B);
fprintf('  v analytical                  : %.6e m\n',v_exact_B);

%% Maximum and minimum contour values

fields_num = {'U','V','SXX','SYY','TXY'};

field_names = {'Displacement u [m]', ...
               'Displacement v [m]', ...
               'Stress XX [Pa]', ...
               'Stress YY [Pa]', ...
               'Shear stress XY [Pa]'};

% Collect numerical and exact values from both patches
num_all = cell(1,5);
ex_all  = cell(1,5);

for p = 1:numel(field_patch)

    Z = field_patch{p};

    X = Z.X(:);
    Y = Z.Y(:);

    % Exact displacement
    [Uex,Vex] = ExactDisplacement(X,Y,Cm,E,nu,a,Tinf, ...
        benchmark_case,eps_x,eps_y,gam_xy);

    % Exact stresses
    Sex = zeros(numel(X),3);

    for j = 1:numel(X)

        Sex(j,:) = ExactStress(X(j),Y(j), ...
            Cm,E,nu,a,Tinf,benchmark_case, ...
            eps_x,eps_y,gam_xy).';

    end

    exact_values = {Uex,Vex, ...
                    Sex(:,1),Sex(:,2),Sex(:,3)};

    for k = 1:5

        Znum = Z.(fields_num{k});

        num_all{k} = [num_all{k}; Znum(:)];
        ex_all{k}  = [ex_all{k}; exact_values{k}(:)];

    end

end

fprintf('\n========== MAXIMUM AND MINIMUM VALUES ==========\n');

for k = 1:5

    fprintf('\n%s\n',field_names{k});

    fprintf('  Numerical Min : %+.8e\n',min(num_all{k}));
    fprintf('  Numerical Max : %+.8e\n',max(num_all{k}));

    fprintf('  Exact Min     : %+.8e\n',min(ex_all{k}));
    fprintf('  Exact Max     : %+.8e\n',max(ex_all{k}));

end

fprintf('\n================================================\n');


%% 9. Plots
% PlotResults(field_patch,node_xy,element_node,boundary_edges,element_type, ...
%     Ucoef,Vcoef,a,L,stress_range,benchmark_case);


%% Nodal stress averaging for visualization

stress_avg = Recover_AveragedNodalStress( ...
    node_xy,element_node,Cm,Ucoef,Vcoef);

field_smooth = Recover_SmoothStress( ...
    field_patch,mr,mt,element_node, ...
    element_patch,element_ij,stress_avg);

%============================================
% change "field_patch" to "field_smooth"
PlotResults(field_smooth,node_xy,element_node,boundary_edges,element_type, ...
    Ucoef,Vcoef,a,L,stress_range,benchmark_case, ...
    axis_fontsize,disp_clim,stress_clim);

%% =======================================================================
% Local functions
% ========================================================================
function [node_data,node_xy,element_node,element_patch,element_ij,bedges,ipairs]= ...
    Create_TwoPatchMesh(a,L,mr,mt,element_type)
if strcmp(element_type,'Q4'),step=2;nen=4;else,step=1;nen=8;end
lid=zeros(2,2*mr+1,2*mt+1);node_xy=zeros(0,2);node_data=zeros(0,3);
next=0;
for p=1:2
    for jb=0:step:2*mt
        for ia=0:step:2*mr
            if strcmp(element_type,'Q8') && mod(ia,2)==1 && mod(jb,2)==1,continue,end
            if p==2 && jb==0
                lid(p,ia+1,jb+1)=lid(1,ia+1,2*mt+1);continue
            end
            next=next+1;ar=ia/(2*mr);bt=jb/(2*mt);
            lid(p,ia+1,jb+1)=next;node_xy(next,:)=NURBS_TwoPatchMap(p,ar,bt,a,L);
            node_data(next,:)=[p,ar,bt];
        end
    end
end
element_node=zeros(2*mr*mt,nen);element_patch=zeros(2*mr*mt,1);element_ij=zeros(2*mr*mt,2);
e=0;bedges=zeros(0,3);
for p=1:2
    for j=1:mt
        for i=1:mr
            e=e+1;i0=2*(i-1);i1=2*i;j0=2*(j-1);j1=2*j;
            c=[lid(p,i0+1,j0+1),lid(p,i1+1,j0+1),lid(p,i1+1,j1+1),lid(p,i0+1,j1+1)];
            if strcmp(element_type,'Q4')
                element_node(e,:)=c;
            else
                element_node(e,:)=[c,lid(p,i0+2,j0+1),lid(p,i1+1,j0+2), ...
                    lid(p,i0+2,j1+1),lid(p,i0+1,j0+2)];
            end
            element_patch(e)=p;element_ij(e,:)=[i,j];
            if p==1 && j==1,bedges(end+1,:)=[e,1,1];end
            if i==mr,bedges(end+1,:)=[e,2,2+(p-1)];end
            if p==2 && j==mt,bedges(end+1,:)=[e,3,4];end
            if i==1,bedges(end+1,:)=[e,4,5];end
        end
    end
end
ipairs=[squeeze(lid(1,1:step:2*mr+1,2*mt+1)),squeeze(lid(2,1:step:2*mr+1,1))];
end

function [xy,J]=NURBS_TwoPatchMap(p,ar,bt,a,L)
w=cos(pi/8);c=1/sqrt(2);h=sqrt(2)-1;
if p==1
    Pin=[a,0;a,a*h;a*c,a*c];Pout=[L,0;L,L*h;L,L];
else
    Pin=[a*c,a*c;a*h,a;0,a];Pout=[L,L;L*h,L;0,L];
end
A=[1-ar,ar];dA=[-1,1];B=[(1-bt)^2,2*bt*(1-bt),bt^2];dB=[-2*(1-bt),2-4*bt,2*bt];
P=zeros(2,3,2);P(1,:,:)=reshape(Pin,[1,3,2]);P(2,:,:)=reshape(Pout,[1,3,2]);wj=[1,w,1];
W=0;Wa=0;Wb=0;S=[0,0];Sa=[0,0];Sb=[0,0];
for i=1:2
    for j=1:3
        q=A(i)*B(j)*wj(j);qa=dA(i)*B(j)*wj(j);qb=A(i)*dB(j)*wj(j);
        pt=squeeze(P(i,j,:))';W=W+q;Wa=Wa+qa;Wb=Wb+qb;S=S+q*pt;Sa=Sa+qa*pt;Sb=Sb+qb*pt;
    end
end
xy=S/W;dxyda=(Sa*W-S*Wa)/W^2;dxydB=(Sb*W-S*Wb)/W^2;J=[dxyda;dxydB];
end

function [N,dNdxi,dNdeta]=FEM_ShapeFunction(xi,eta)
if 4==4
    N=0.25*[(1-xi)*(1-eta),(1+xi)*(1-eta),(1+xi)*(1+eta),(1-xi)*(1+eta)];
    dNdxi=0.25*[-(1-eta),(1-eta),(1+eta),-(1+eta)];
    dNdeta=0.25*[-(1-xi),-(1+xi),(1+xi),(1-xi)];
else
    N=[-0.25*(1-xi)*(1-eta)*(1+xi+eta),-0.25*(1+xi)*(1-eta)*(1-xi+eta), ...
       -0.25*(1+xi)*(1+eta)*(1-xi-eta),-0.25*(1-xi)*(1+eta)*(1+xi-eta), ...
       0.5*(1-xi^2)*(1-eta),0.5*(1+xi)*(1-eta^2), ...
       0.5*(1-xi^2)*(1+eta),0.5*(1-xi)*(1-eta^2)];
    dNdxi=[0.25*(1-eta)*(2*xi+eta),0.25*(1-eta)*(2*xi-eta), ...
        0.25*(1+eta)*(2*xi+eta),0.25*(1+eta)*(2*xi-eta), ...
        -xi*(1-eta),0.5*(1-eta^2),-xi*(1+eta),-0.5*(1-eta^2)];
    dNdeta=[0.25*(1-xi)*(xi+2*eta),0.25*(1+xi)*(-xi+2*eta), ...
        0.25*(1+xi)*(xi+2*eta),0.25*(1-xi)*(-xi+2*eta), ...
        -0.5*(1-xi^2),-(1+xi)*eta,0.5*(1-xi^2),-(1-xi)*eta];
end
end

function [xi,eta,td]=Edge_NaturalCoordinate(side,s)
switch side
    case 1,xi=s;eta=-1;td=1;
    case 2,xi=1;eta=s;td=2;
    case 3,xi=s;eta=1;td=1;
    otherwise,xi=-1;eta=s;td=2;
end
end

function [u,v]=ExactDisplacement(x,y,Cm,E,nu,a,Tinf,case_name,ex,ey,gxy)
if strcmp(case_name,'CONSTANT_STRAIN'),u=ex*x;v=ey*y;return,end
if strcmp(case_name,'PURE_SHEAR'),u=0.5*gxy*y;v=0.5*gxy*x;return,end
r=hypot(x,y);th=atan2(y,x);r=max(r,a*1e-12);
f0=Tinf/(2*E)*((1-nu)*r+(1+nu)*a^2./r);
f2=Tinf/(2*E)*((1+nu)*r+4*a^2./r-(1+nu)*a^4./r.^3);
g2=Tinf/(2*E)*(-(1+nu)*r+2*(nu-1)*a^2./r-(1+nu)*a^4./r.^3);
ur=f0+f2.*cos(2*th);ut=g2.*sin(2*th);
u=ur.*cos(th)-ut.*sin(th);v=ur.*sin(th)+ut.*cos(th);
end

function s=ExactStress(x,y,Cm,E,nu,a,Tinf,case_name,ex,ey,gxy)
if strcmp(case_name,'CONSTANT_STRAIN'),s=Cm*[ex;ey;0];return,end
if strcmp(case_name,'PURE_SHEAR'),s=Cm*[0;0;gxy];return,end
r=hypot(x,y);th=atan2(y,x);A=(a/r)^2;B=A^2;
srr=0.5*Tinf*((1-A)+(1-4*A+3*B)*cos(2*th));
stt=0.5*Tinf*((1+A)-(1+3*B)*cos(2*th));
srt=-0.5*Tinf*(1+2*A-3*B)*sin(2*th);
c=cos(th);q=sin(th);
sxx=srr*c^2+stt*q^2-2*srt*q*c;
syy=srr*q^2+stt*c^2+2*srt*q*c;
txy=(srr-stt)*q*c+srt*(c^2-q^2);s=[sxx;syy;txy];
end

function tr=ExactTraction(x,y,n,Cm,E,nu,a,Tinf,case_name,ex,ey,gxy)
s=ExactStress(x,y,Cm,E,nu,a,Tinf,case_name,ex,ey,gxy);
tr=[s(1)*n(1)+s(3)*n(2);s(3)*n(1)+s(2)*n(2)];
end

function [R,M]=ReferenceOuterResultant(a,L,t,Cm,E,nu,Tinf,case_name,ex,ey,gxy)
[gp,gw]=Gauss_Legendre(9);R=zeros(2,1);M=0;
for p=1:2
    for k=1:numel(gp)
        bt=0.5*(gp(k)+1);[xy,J]=NURBS_TwoPatchMap(p,1,bt,a,L);
        tangent=J(2,:)*0.5;jac=hypot(tangent(1),tangent(2));n=[tangent(2);-tangent(1)]/jac;
        tr=ExactTraction(xy(1),xy(2),n,Cm,E,nu,a,Tinf,case_name,ex,ey,gxy);
        dl=jac*gw(k)*t;R=R+tr*dl;M=M+(xy(1)*tr(2)-xy(2)*tr(1))*dl;
    end
end
end

function err=Integrated_ErrorMeasures(xy,en,gp,gw,Cm,U,V,E,nu,a,Tinf,case_name,ex,ey,gxy,t)
err.eu=0;err.ev=0;err.nu=0;err.nv=0;err.es=0;err.ns=0;err.ee=0;err.ne=0;
for e=1:size(en,1)
    conn=en(e,:);xe=xy(conn,1);ye=xy(conn,2);ue=U(conn);ve=V(conn);nen=numel(conn);
    for i=1:numel(gp)
        for j=1:numel(gp)
            [N,dxi,deta]=FEM_ShapeFunction(gp(i),gp(j));J=[dxi*xe,dxi*ye;deta*xe,deta*ye];dJ=det(J);
            dxy=J\[dxi;deta];B=[dxy(1,:),zeros(1,nen);zeros(1,nen),dxy(2,:);dxy(2,:),dxy(1,:)];
            d=[ue;ve];sn=Cm*B*d;x=N*xe;y=N*ye;[ux,vx]=ExactDisplacement(x,y,Cm,E,nu,a,Tinf,case_name,ex,ey,gxy);
            se=ExactStress(x,y,Cm,E,nu,a,Tinf,case_name,ex,ey,gxy);W=gw(i)*gw(j)*dJ*t;
            err.eu=err.eu+(N*ue-ux)^2*W;err.ev=err.ev+(N*ve-vx)^2*W;err.nu=err.nu+ux^2*W;err.nv=err.nv+vx^2*W;
            ds=sn-se;err.es=err.es+dot(ds,ds)*W;err.ns=err.ns+dot(se,se)*W;
            err.ee=err.ee+ds'*(Cm\ds)*W;err.ne=err.ne+se'*(Cm\se)*W;
        end
    end
end
end

function [field,srange]=Recover_ContinuousFields(a,L,mr,mt,nr,nt,xy,en,ep,eij,Cm,U,V)
field=cell(2,1);allstress=[];
for p=1:2
    X=nan(nt,nr);Y=X;UU=X;VV=X;SXX=X;SYY=X;TXY=X;
    for jb=1:nt
        bt=(jb-1)/(nt-1);j=min(floor(bt*mt)+1,mt);eta=2*(bt-(j-1)/mt)*mt-1;
        for ia=1:nr
            ar=(ia-1)/(nr-1);i=min(floor(ar*mr)+1,mr);xi=2*(ar-(i-1)/mr)*mr-1;
            e=find(ep==p & eij(:,1)==i & eij(:,2)==j,1);conn=en(e,:);xe=xy(conn,1);ye=xy(conn,2);
            [N,dxi,deta]=FEM_ShapeFunction(xi,eta);J=[dxi*xe,dxi*ye;deta*xe,deta*ye];dxy=J\[dxi;deta];nen=numel(conn);
            B=[dxy(1,:),zeros(1,nen);zeros(1,nen),dxy(2,:);dxy(2,:),dxy(1,:)];s=Cm*B*[U(conn);V(conn)];
            X(jb,ia)=N*xe;Y(jb,ia)=N*ye;UU(jb,ia)=N*U(conn);VV(jb,ia)=N*V(conn);SXX(jb,ia)=s(1);SYY(jb,ia)=s(2);TXY(jb,ia)=s(3);
        end
    end
    field{p}=struct('X',X,'Y',Y,'U',UU,'V',VV,'SXX',SXX,'SYY',SYY,'TXY',TXY);allstress=[allstress;SXX(:);SYY(:);TXY(:)];
end
srange=[min(allstress),max(allstress)];
end

function [minJ,maxhole,ierr]=GeometryDiagnostics(a,L,mr,mt,xy,en,ep,eij,gp)
minJ=inf;maxhole=0;ierr=0;svec=linspace(-1,1,81);
for p=1:2
    for ar=0.5*(gp+1)
        for bt=0.5*(gp+1)
            [~,J]=NURBS_TwoPatchMap(p,ar,bt,a,L);minJ=min(minJ,det(J));
        end
    end
    for j=1:mt
        e=find(ep==p & eij(:,1)==1 & eij(:,2)==j,1);conn=en(e,:);xe=xy(conn,1);ye=xy(conn,2);
        for s=svec,[N,~,~]=FEM_ShapeFunction(-1,s);maxhole=max(maxhole,abs(hypot(N*xe,N*ye)-a));end
    end
end
for i=1:mr
    e1=find(ep==1 & eij(:,1)==i & eij(:,2)==mt,1);e2=find(ep==2 & eij(:,1)==i & eij(:,2)==1,1);
    c1=en(e1,:);c2=en(e2,:);
    for s=svec
        [N1,~,~]=FEM_ShapeFunction(s,1);[N2,~,~]=FEM_ShapeFunction(s,-1);
        ierr=max(ierr,norm([N1*xy(c1,1)-N2*xy(c2,1),N1*xy(c1,2)-N2*xy(c2,2)]));
    end
end
end

function [reljump,maxjump]=InterfaceTractionJump(xy,en,ep,eij,Cm,U,V,mr,mt,gp,gw,Tscale)
num=0;den=0;maxjump=0;
for i=1:mr
    e1=find(ep==1 & eij(:,1)==i & eij(:,2)==mt,1);e2=find(ep==2 & eij(:,1)==i & eij(:,2)==1,1);
    for k=1:numel(gp)
        [s1,x1,t1]=StressAtEdge(e1,3,gp(k),xy,en,Cm,U,V);[s2,~,~]=StressAtEdge(e2,1,gp(k),xy,en,Cm,U,V);
        n=[-t1(2);t1(1)]/norm(t1);q1=[s1(1)*n(1)+s1(3)*n(2);s1(3)*n(1)+s1(2)*n(2)];
        q2=[s2(1)*n(1)+s2(3)*n(2);s2(3)*n(1)+s2(2)*n(2)];jump=q1-q2;dl=norm(t1)*gw(k);
        num=num+dot(jump,jump)*dl;den=den+0.5*(dot(q1,q1)+dot(q2,q2))*dl;maxjump=max(maxjump,norm(jump));
    end
end
reljump=sqrt(num/max([den,Tscale^2*eps]));
end

function [reltr,maxtr]=HoleTractionCheck(xy,en,bedges,Cm,U,V,gp,gw,Tscale)
num=0;length=0;maxtr=0;
for ib=1:size(bedges,1)
    if bedges(ib,3)~=5,continue,end;e=bedges(ib,1);side=bedges(ib,2);
    for k=1:numel(gp)
        [s,x,tan]=StressAtEdge(e,side,gp(k),xy,en,Cm,U,V);n=[-tan(2);tan(1)]/norm(tan);
        tr=[s(1)*n(1)+s(3)*n(2);s(3)*n(1)+s(2)*n(2)];dl=norm(tan)*gw(k);num=num+dot(tr,tr)*dl;length=length+dl;maxtr=max(maxtr,norm(tr));
    end
end
reltr=sqrt(num/max(length*Tscale^2,eps));
end

function [s,x,tan]=StressAtEdge(e,side,z,xy,en,Cm,U,V)
[xi,eta,td]=Edge_NaturalCoordinate(side,z);conn=en(e,:);xe=xy(conn,1);ye=xy(conn,2);[N,dxi,deta]=FEM_ShapeFunction(xi,eta);
J=[dxi*xe,dxi*ye;deta*xe,deta*ye];dxy=J\[dxi;deta];nen=numel(conn);B=[dxy(1,:),zeros(1,nen);zeros(1,nen),dxy(2,:);dxy(2,:),dxy(1,:)];s=Cm*B*[U(conn);V(conn)];x=[N*xe,N*ye];
if td==1,tan=[dxi*xe,dxi*ye];else,tan=[deta*xe,deta*ye];end
end

function probe=KirschProbe(xy,en,ep,eij,Cm,U,V,a,mr,mt,Tinf,case_name)
probe.sxx_num=NaN;probe.sxx_exact=NaN;probe.rel_error=NaN;
if ~strcmp(case_name,'KIRSCH'),return,end
e=find(ep==2 & eij(:,1)==1 & eij(:,2)==mt,1);conn=en(e,:);xe=xy(conn,1);ye=xy(conn,2);
[~,dxi,deta]=FEM_ShapeFunction(-1+1e-8,1);J=[dxi*xe,dxi*ye;deta*xe,deta*ye];dxy=J\[dxi;deta];nen=numel(conn);
B=[dxy(1,:),zeros(1,nen);zeros(1,nen),dxy(2,:);dxy(2,:),dxy(1,:)];s=Cm*B*[U(conn);V(conn)];probe.sxx_num=s(1);probe.sxx_exact=3*Tinf;probe.rel_error=abs(probe.sxx_num-probe.sxx_exact)/abs(probe.sxx_exact);
end

% function PlotResults(field,xy,en,bedges,etype,U,V,a,L,srange,case_name)
function PlotResults(field,xy,en,bedges,etype,U,V,a,L,srange,case_name, ...
    axis_fontsize,disp_clim,stress_clim)
% figure('Color','w','Name','Displacement contours');
% for k=1:2
%     subplot(1,2,k);hold on
%     for p=1:2
%         if k==1,Z=field{p}.U;ttl='u [m]';else,Z=field{p}.V;ttl='v [m]';end
%         surf(field{p}.X,field{p}.Y,Z,'EdgeColor','none');
%     end
%     view(2);axis equal tight;colorbar;xlabel('x [m]');ylabel('y [m]');title(ttl);
%     colormap(gca,jet);

%% Displacement contours

figure('Color','w','Name','Displacement contours');

names = {'U','V'};
ttl = {'Displacement, u [m]', ...
       'Displacement, v [m]'};

for k = 1:2

    subplot(1,2,k);
    hold on;

    for p = 1:2

        Z = field{p}.(names{k});

        surf(field{p}.X,field{p}.Y,Z, ...
            'EdgeColor','none', 'Facecolor','interp');
    end

    view(2);
    axis equal tight;
    box on;
    grid off;

    % Font size settings
    set(gca,'FontSize',axis_fontsize);

    xlabel('x [m]','FontSize',axis_fontsize);
    ylabel('y [m]','FontSize',axis_fontsize);
    title(ttl{k},'FontSize',axis_fontsize);

    % Colormap and fixed colorbar limits
    colormap(gca,jet);
    clim(disp_clim(k,:));

    cb = colorbar;
    cb.FontSize = axis_fontsize;
    switch k

        case 1
        cb.Ticks = 0:0.005:0.015;

        case 2
        cb.Ticks = -0.005:0.001:0.000;
    end

    hold off;

end


% figure('Color','w','Name','Stress contours');names={'SXX','SYY','TXY'};ttl={'sigma_{xx}','sigma_{yy}','tau_{xy}'};
% for k=1:3
%     subplot(1,3,k);hold on
%     for p=1:2,surf(field{p}.X,field{p}.Y,field{p}.(names{k}),'EdgeColor','none');end
%     view(2);axis equal tight;colorbar;xlabel('x [m]');ylabel('y [m]');title([ttl{k},' [Pa]']);
%     colormap(gca,jet); 
% end

%% Stress contours

figure('Color','w','Name','Stress contours');

names = {'SXX','SYY','TXY'};

ttl = {'\sigma_{xx} [Pa]', ...
       '\sigma_{yy} [Pa]', ...
       '\tau_{xy} [Pa]'};

for k = 1:3

    subplot(1,3,k);
    hold on;

    for p = 1:2

        % surf(field{p}.X,field{p}.Y,field{p}.(names{k}),'EdgeColor','none');
    surf(field{p}.X,field{p}.Y,zeros(size(field{p}.X)),field{p}.(names{k}),'EdgeColor','none','FaceColor','interp');
    end

    view(2);
    axis equal tight;
    box on;
    grid off;

    % Font size settings
    set(gca,'FontSize',axis_fontsize);

    xlabel('x [m]','FontSize',axis_fontsize);
    ylabel('y [m]','FontSize',axis_fontsize);
    title(ttl{k},'FontSize',axis_fontsize);

    % Colormap and fixed colorbar limits
    colormap(gca,jet);
    clim(stress_clim(k,:));

    cb = colorbar;
    cb.FontSize = axis_fontsize;
   
    switch k

        case 1
        cb.Ticks = -1000:1000:3100;

        case 2
        cb.Ticks = -1200:600:1200;

        case 3
        cb.Ticks = -1000:500:1000;

    end

    hold off;

end

figure('Color','w','Name','Mesh and deformed mesh');
subplot(1,2,1);hold on;PlotFEMMesh(xy,en,'k-','LineWidth',1);PlotExactBoundary(a,L);axis equal tight;title(['Two-patch ',etype,' mesh']);xlabel('x [m]');ylabel('y [m]');
subplot(1,2,2);hold on;umax=max(hypot(U,V));if umax>0,scale=.12*L/umax;else,scale=1;end
PlotFEMMesh(xy+[scale*U,scale*V],en,'b-','LineWidth',1.3);PlotFEMMesh(xy,en,'--','LineWidth',.5);axis equal tight;title(sprintf('Deformed mesh, scale = %.2e',scale));xlabel('x [m]');ylabel('y [m]');
figure('Color','w','Name','Boundary conditions');hold on;PlotFEMMesh(xy,en,'Color',[.75,.75,.75]);PlotExactBoundary(a,L);
for i=1:size(bedges,1),e=bedges(i,1);s=bedges(i,2);bid=bedges(i,3);conn=en(e,:);[xi,eta]=Edge_NaturalCoordinate(s,0);[N,~,~]=FEM_ShapeFunction(xi,eta);pt=[N*xy(conn,1),N*xy(conn,2)];text(pt(1),pt(2),sprintf(' B%d',bid),'Color',[.7,0,0]);end
axis equal tight;xlabel('x [m]');ylabel('y [m]');title(['Boundary IDs; case = ',strrep(case_name,'_',' ')]);
figure('Color','w','Name','Exact two-patch NURBS reference');hold on;PlotNURBSControlNet(a,L);PlotExactBoundary(a,L);
axis equal tight;grid on;xlabel('x [m]');ylabel('y [m]');title('Exact two-patch NURBS control nets and shared interface');

end

function PlotFEMMesh(xy,en,varargin)
svec=linspace(-1,1,2);
for e=1:size(en,1)
    conn=en(e,:);xe=xy(conn,1);ye=xy(conn,2);
    for side=1:4
        xx=zeros(size(svec));yy=xx;
        for k=1:numel(svec),[xi,eta]=Edge_NaturalCoordinate(side,svec(k));[N,~,~]=FEM_ShapeFunction(xi,eta);xx(k)=N*xe;yy(k)=N*ye;end
        plot(xx,yy,varargin{:});
    end
end
end

function PlotExactBoundary(a,L)
th=linspace(0,pi/2,241);plot(a*cos(th),a*sin(th),'r-','LineWidth',1.5);plot([a,L,L],[0,0,L],'r-','LineWidth',1.2);plot([L,0,0],[L,L,a],'r-','LineWidth',1.2);plot([a/sqrt(2),L],[a/sqrt(2),L],'m--','LineWidth',1.2);
end

function PlotNURBSControlNet(a,L)
c=1/sqrt(2);h=sqrt(2)-1;
Pin1=[a,0;a,a*h;a*c,a*c];Pout1=[L,0;L,L*h;L,L];
Pin2=[a*c,a*c;a*h,a;0,a];Pout2=[L,L;L*h,L;0,L];
for p=1:2
    if p==1,Pi=Pin1;Po=Pout1;col=[0,.45,.74];else,Pi=Pin2;Po=Pout2;col=[.85,.33,.10];end
    plot(Pi(:,1),Pi(:,2),'--','Color',col);plot(Po(:,1),Po(:,2),'--','Color',col);
    for j=1:3,plot([Pi(j,1),Po(j,1)],[Pi(j,2),Po(j,2)],'--','Color',col);end
    P=[Pi;Po];plot(P(:,1),P(:,2),'s','Color',col,'MarkerFaceColor','w');
end
end

function [gp,gw]=Gauss_Legendre(ng)
switch ng
    case 2,gp=[-1,1]/sqrt(3);gw=[1,1];
    case 3,gp=[-sqrt(3/5),0,sqrt(3/5)];gw=[5/9,8/9,5/9];
    case 9
        gp=[-0.968160239507626,-0.836031107326636,-0.613371432700590,-0.324253423403809,0,0.324253423403809,0.613371432700590,0.836031107326636,0.968160239507626];
        gw=[0.081274388361574,0.180648160694857,0.260610696402935,0.312347077040003,0.330239355001260,0.312347077040003,0.260610696402935,0.180648160694857,0.081274388361574];
    otherwise,error('Unsupported Gauss order.');
end
end

function value=ternary(condition,true_value,false_value)
if condition,value=true_value;else,value=false_value;end
end

%% Additional codes: for stress averaging
function stress_avg = Recover_AveragedNodalStress( ...
    node_xy,element_node,Cm,U,V)

nnode = size(node_xy,1);
nelem = size(element_node,1);

stress_sum = zeros(nnode,3);
stress_count = zeros(nnode,1);

% Q4 natural coordinates at corner nodes
natural_nodes = [-1,-1;
                  1,-1;
                  1, 1;
                 -1, 1];

for e = 1:nelem

    conn = element_node(e,:);

    xe = node_xy(conn,1);
    ye = node_xy(conn,2);

    Ue = U(conn);
    Ve = V(conn);

    for k = 1:4

        xi  = natural_nodes(k,1);
        eta = natural_nodes(k,2);

        [~,dxi,deta] = FEM_ShapeFunction(xi,eta);

        J = [dxi*xe,  dxi*ye;
             deta*xe, deta*ye];

        dxy = J\[dxi;deta];

        strain = [dxy(1,:)*Ue;
                  dxy(2,:)*Ve;
                  dxy(2,:)*Ue+dxy(1,:)*Ve];

        stress = Cm*strain;

        id = conn(k);

        stress_sum(id,:) = ...
            stress_sum(id,:) + stress.';

        stress_count(id) = stress_count(id)+1;

    end
end

% Average stress contributions at shared nodes
stress_avg = stress_sum ./ stress_count;

end

function field_smooth = Recover_SmoothStress( ...
    field,mr,mt,element_node,element_patch, ...
    element_ij,stress_avg)

field_smooth = field;

for p = 1:numel(field)

    [nt,nr] = size(field{p}.X);

    for jb = 1:nt

        bt = (jb-1)/(nt-1);

        j = min(floor(bt*mt)+1,mt);

        eta = 2*(bt-(j-1)/mt)*mt-1;

        for ia = 1:nr

            ar = (ia-1)/(nr-1);

            i = min(floor(ar*mr)+1,mr);

            xi = 2*(ar-(i-1)/mr)*mr-1;

            e = find(element_patch==p & ...
                element_ij(:,1)==i & ...
                element_ij(:,2)==j,1);

            conn = element_node(e,:);

            N = FEM_ShapeFunction(xi,eta);

            % Interpolate averaged nodal stresses
            s = N*stress_avg(conn,:);

            field_smooth{p}.SXX(jb,ia) = s(1);
            field_smooth{p}.SYY(jb,ia) = s(2);
            field_smooth{p}.TXY(jb,ia) = s(3);

        end
    end
end

end