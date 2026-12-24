% ========================================================================
% File    : FEM_QANNULUS_Q4_PS.m
% Project : Common 2D Plane-Stress Benchmark and Cross-Validation Suite
% Method  : Conventional isoparametric finite element method (FEM)
% Element : Q4 (fixed standalone formulation)
% Case    : QUARTER-ANNULUS PRESSURISED THICK-CYLINDER BENCHMARK
%
% This file is fully standalone. Displacement is recovered by N*d_e,
% stress by C*B*d_e, and every mesh edge is evaluated using the actual
% Q4 shape functions.
% ========================================================================

clc; clear; close all;

%% 1. Material, geometry and benchmark parameters
E  = 1e5;                       % Young modulus [Pa]
nu = 0.30;                        % Poisson ratio
t  = 0.01;                        % thickness [m]
Cm = (E/(1-nu^2))*[1,nu,0;nu,1,0;0,0,(1-nu)/2];

Ri = 1.0;                         % inner radius [m]
Ro = 2.0;                         % outer radius [m]
mx = 10;                           % radial element divisions
my = 10;                           % circumferential element divisions
nplot_a = 101;
nplot_b = 101;

eps_x  = 1.0e-3;
eps_y  = 0.5e-3;
gam_xy = 1.0e-3;
p_inner = 1.0e3;                 % internal pressure [Pa]
p_outer = 0.0;                   % external pressure [Pa]

nen = 4; ng = 2;
interpolation_description = 'bilinear isoparametric';
element_type = 'Q4';
benchmark_case = 'LAME_CYLINDER';
[gp,gw] = Gauss_Legendre(ng);

case_label = 'QUARTER-ANNULUS PRESSURISED THICK-CYLINDER BENCHMARK';
exact_strain = [];
stress_const = [];
is_patch = false;

% Exact rational surface: radial degree 1, angular degree 2.
nurbs.p = 1; nurbs.q = 2;
nurbs.knot_a = [0 0 1 1];
nurbs.knot_b = [0 0 0 1 1 1];
w45 = 1/sqrt(2);
nurbs.Bcp = [Ri,0;Ro,0; Ri,Ri;Ro,Ro; 0,Ri;0,Ro];
nurbs.wcp = [1;1;w45;w45;1;1];

%% GENERATE Q4 MESH 
%% 2. Q4 discretisation sampled from the exact NURBS geometry
[node_ab,node_xy,element_node] = Create_QuarterAnnulusMesh( ...
    Ri,Ro,mx,my,element_type);
nnode = size(node_xy,1);
nelem = size(element_node,1);
ndof = 2*nnode;

%% EXACT SOLUTION
[u_exact_node,v_exact_node,stress_exact_node] = ExactSolution( ...
    node_xy(:,1),node_xy(:,2),Cm,benchmark_case,eps_x,eps_y,gam_xy, ...
    E,nu,Ri,Ro,p_inner,p_outer);

%% 3. Global stiffness assembly
assembly_clock = tic;
K = sparse(ndof,ndof);
F = zeros(ndof,1);
min_detJ = inf;
domain_gp_count = 0;
fem_area = 0;

for e = 1:nelem
    conn = element_node(e,:);
    xe = node_xy(conn,1); ye = node_xy(conn,2);
    Ke = zeros(2*nen,2*nen);
    for ig = 1:ng
        for jg = 1:ng
            [~,dNdxi,dNdeta] = FEM_ShapeFunction( ...
                element_type,gp(ig),gp(jg));
            J = [dNdxi*xe,dNdxi*ye;dNdeta*xe,dNdeta*ye];
            detJ = det(J);
            min_detJ = min(min_detJ,detJ);
            if detJ <= 0
                error('Non-positive element Jacobian in element %d.',e);
            end
            dNxy = J\[dNdxi;dNdeta];
            B = [dNxy(1,:),zeros(1,nen); ...
                 zeros(1,nen),dNxy(2,:); ...
                 dNxy(2,:),dNxy(1,:)];
            W = gw(ig)*gw(jg)*detJ*t;
            Ke = Ke+B'*Cm*B*W;
            fem_area = fem_area+gw(ig)*gw(jg)*detJ;
            domain_gp_count = domain_gp_count+1;
        end
    end
    edof = [conn,nnode+conn];
    K(edof,edof) = K(edof,edof)+Ke;
end

%% 4. Natural boundary integration
% Side numbering: 1 bottom radial, 2 outer arc, 3 top radial, 4 inner arc.
boundary_sets = {1:mx, mx:mx:nelem, (my-1)*mx+(1:mx), 1:mx:nelem};
natural_sides = 4;
applied_resultant = zeros(2,1);
natural_gp_count = 0;

for side = natural_sides
    for e = boundary_sets{side}
        conn = element_node(e,:);
        xe = node_xy(conn,1); ye = node_xy(conn,2);
        for ig = 1:ng
            [xi,eta,tangent_direction] = Edge_NaturalCoordinate(side,gp(ig));
            [N,dNdxi,dNdeta] = FEM_ShapeFunction(element_type,xi,eta);
            if tangent_direction == 1
                dxds = dNdxi*xe; dyds = dNdxi*ye;
            else
                dxds = dNdeta*xe; dyds = dNdeta*ye;
            end
            jac_edge = hypot(dxds,dyds);
            if side == 1 || side == 2
                normal = [dyds;-dxds]/jac_edge;
            else
                normal = [-dyds;dxds]/jac_edge;
            end
            x = N*xe; y = N*ye;
            traction = BoundaryTraction(x,y,normal,Cm,benchmark_case, ...
                eps_x,eps_y,gam_xy,p_inner);
            dline = jac_edge*gw(ig)*t;
            F(conn) = F(conn)+N'*traction(1)*dline;
            F(nnode+conn) = F(nnode+conn)+N'*traction(2)*dline;
            applied_resultant = applied_resultant+traction*dline;
            natural_gp_count = natural_gp_count+1;
        end
    end
end
assembly_time = toc(assembly_clock);

expected_resultant = t*p_inner*Ri*[1;1];
resultant_rel_error = norm(applied_resultant-expected_resultant)/ ...
    max(norm(expected_resultant),eps);

%% 5. Essential boundary conditions
tol = 1e-12;
inner_nodes  = find(abs(node_ab(:,1)) < tol);
bottom_nodes = find(abs(node_ab(:,2)) < tol);
top_nodes    = find(abs(node_ab(:,2)-1) < tol);
% Symmetry: v=0 on theta=0 and u=0 on theta=pi/2.
fixed_dof = [nnode+bottom_nodes;top_nodes];
fixed_value = zeros(size(fixed_dof));

Kbc = K;
Fbc = F-Kbc(:,fixed_dof)*fixed_value;
Kbc(:,fixed_dof) = 0;
Kbc(fixed_dof,:) = 0;
Kbc(sub2ind([ndof,ndof],fixed_dof,fixed_dof)) = 1;
Fbc(fixed_dof) = fixed_value;

%% 6. Scaled linear solution and algebraic diagnostics
row_scale = full(max(abs(Kbc),[],2));
if any(row_scale == 0), error('Zero row detected in Kbc.'); end
Ksolve = spdiags(1./row_scale,0,ndof,ndof)*Kbc;
Fsolve = Fbc./row_scale;
Ksolve_full = full(Ksolve);
rcond_Ksolve = rcond(Ksolve_full);
svals = svd(Ksolve_full);
rank_1e12 = sum(svals > 1e-12*svals(1));
rank_1e14 = sum(svals > 1e-14*svals(1));

solve_clock = tic;
Uglobal = Ksolve\Fsolve;
solve_time = toc(solve_clock);
algebraic_residual = norm(Ksolve*Uglobal-Fsolve)/max(norm(Fsolve),eps);
Ucoef = Uglobal(1:nnode);
Vcoef = Uglobal(nnode+1:end);

reaction = K*Uglobal-F;
integrated_reaction = [sum(reaction(fixed_dof(fixed_dof<=nnode))); ...
    sum(reaction(fixed_dof(fixed_dof>nnode)))];
equilibrium_error = norm(applied_resultant+integrated_reaction)/ ...
    max(norm(applied_resultant),eps);

%% 7. Error norms, geometry diagnostics and direct field recovery
recovery_clock = tic;
err = Integrated_ErrorMeasures(node_xy,element_node,element_type,gp,gw, ...
    Cm,Ucoef,Vcoef,benchmark_case,eps_x,eps_y,gam_xy,E,nu,Ri,Ro, ...
    p_inner,p_outer,t);
rel_L2_u = sqrt(err.eu/max(err.nu,eps));
rel_L2_v = sqrt(err.ev/max(err.nv,eps));
rel_L2_stress = sqrt(err.es/max(err.ns,eps));
energy_error_norm = sqrt(max(err.ee,0));
relative_energy_error = sqrt(err.ee/max(err.ne,eps));
max_abs_u = max(abs(Ucoef-u_exact_node));
max_abs_v = max(abs(Vcoef-v_exact_node));

[x_plot,y_plot,u_plot,v_plot,sxx_plot,syy_plot,txy_plot] = ...
    Recover_ContinuousFields(Ri,Ro,mx,my,nplot_a,nplot_b,node_xy, ...
    element_node,element_type,Cm,Ucoef,Vcoef);


%% Averaged stress recovery for visualization only
[sxx_smooth,syy_smooth,txy_smooth] = ...
    Recover_AveragedStresses(mx,my,nplot_a,nplot_b, ...
    node_xy,element_node,element_type,Cm,Ucoef,Vcoef);

%% =======================================================

[maximum_fem_arc_error,minimum_nurbs_detJ] = GeometryDiagnostics( ...
    Ri,Ro,mx,my,element_type,node_xy,element_node,gp);
exact_area = 0.25*pi*(Ro^2-Ri^2);
relative_area_error = abs(fem_area-exact_area)/exact_area;

[e45,xi45,eta45] = ElementAtParam(0,0.5,mx,my);
conn45 = element_node(e45,:);
N45 = FEM_ShapeFunction(element_type,xi45,eta45);
ur45 = ((N45*Ucoef(conn45))+(N45*Vcoef(conn45)))/sqrt(2);
[ue45,ve45] = ExactSolution(Ri/sqrt(2),Ri/sqrt(2),Cm,benchmark_case, ...
    eps_x,eps_y,gam_xy,E,nu,Ri,Ro,p_inner,p_outer);
ur45_exact = (ue45+ve45)/sqrt(2);
relative_inner_displacement_error = abs(ur45-ur45_exact)/abs(ur45_exact);

%% Point A displacement probe: (x,y) = (Ri,0)
distA = hypot(node_xy(:,1)-Ri, node_xy(:,2));
[~,iA] = min(distA);

xA = node_xy(iA,1);
yA = node_xy(iA,2);

uA_num = Ucoef(iA);

[uA_exact,~] = ExactSolution(xA,yA,Cm,benchmark_case, ...
    eps_x,eps_y,gam_xy,E,nu,Ri,Ro,p_inner,p_outer);

rel_err_uA = abs(uA_num-uA_exact)/max(abs(uA_exact),eps);



%% Point B displacement probe: (x,y) = (0,Ri)
distB = hypot(node_xy(:,1), node_xy(:,2)-Ri);
[~,iB] = min(distB);

xB = node_xy(iB,1);
yB = node_xy(iB,2);

vB_num = Vcoef(iB);

[~,vB_exact] = ExactSolution(xB,yB,Cm,benchmark_case, ...
    eps_x,eps_y,gam_xy,E,nu,Ri,Ro,p_inner,p_outer);

rel_err_vB = abs(vB_num-vB_exact)/max(abs(vB_exact),eps);

recovery_time = toc(recovery_clock);
core_time = assembly_time+solve_time+recovery_time;

%% ================================================
%% 8. Summary and automatic verification
nnz_Kbc = nnz(Kbc);
matrix_density = nnz_Kbc/ndof^2;
patch_tolerance = 1e-10;
patch_pass = false;

fprintf('\n============================================================\n');
fprintf(' FEM PLANE-STRESS: %s\n',case_label);
fprintf('============================================================\n');
fprintf('Finite element type             : %s\n',upper(element_type));
fprintf('Interpolation                   : %s\n',interpolation_description);
fprintf('Reference geometry              : exact NURBS quarter-annulus\n');
fprintf('NURBS reference degree (p,q)    : (%d,%d)\n',nurbs.p,nurbs.q);
fprintf('NURBS reference control points  : %d\n',size(nurbs.Bcp,1));
fprintf('Inner / outer radius            : %.3f / %.3f m\n',Ri,Ro);
fprintf('Element divisions (radial x arc): %d x %d\n',mx,my);
fprintf('Field nodes                     : %d\n',nnode);
fprintf('Degrees of freedom              : %d\n',ndof);
fprintf('Elements / integration cells    : %d\n',nelem);
fprintf('Nodes per element               : %d\n',nen);
fprintf('Gauss points per direction      : %d\n',ng);
fprintf('Domain Gauss-point count        : %d\n',domain_gp_count);
fprintf('Natural-boundary GP count       : %d\n',natural_gp_count);
fprintf('Fine plotting grid              : %d x %d\n',nplot_a,nplot_b);
fprintf('Displacement contour recovery   : direct %s shape functions\n',upper(element_type));
fprintf('Stress contour recovery         : direct B*d_e (raw FEM stress)\n');
fprintf('Minimum element det(J)          : %.3e\n',min_detJ);
fprintf('Minimum exact-NURBS det(J_ab)   : %.3e\n\n',minimum_nurbs_detJ);

fprintf('Geometry verification\n');
fprintf('  Exact quarter-annulus area    : %.12e m^2\n',exact_area);
fprintf('  Integrated FEM area           : %.12e m^2\n',fem_area);
fprintf('  Relative FEM area error       : %.3e\n',relative_area_error);
fprintf('  Maximum FEM arc error         : %.3e m\n\n',maximum_fem_arc_error);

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
fprintf('  Expected resultant Fx         : %.6e N\n',expected_resultant(1));
fprintf('  Expected resultant Fy         : %.6e N\n',expected_resultant(2));
fprintf('  Integrated reaction Rx        : %.6e N\n',integrated_reaction(1));
fprintf('  Integrated reaction Ry        : %.6e N\n',integrated_reaction(2));
fprintf('  Relative resultant error      : %.3e\n',resultant_rel_error);
fprintf('  Relative equilibrium error    : %.3e\n\n',equilibrium_error);

fprintf('Displacement and stress errors\n');
fprintf('  Relative L2 error in u        : %.3e\n',rel_L2_u);
fprintf('  Relative L2 error in v        : %.3e\n',rel_L2_v);
fprintf('  Maximum |u-u_exact|           : %.3e m\n',max_abs_u);
fprintf('  Maximum |v-v_exact|           : %.3e m\n',max_abs_v);
fprintf('  Relative L2 stress error      : %.3e\n',rel_L2_stress);
fprintf('  Energy error norm             : %.3e sqrt(J)\n',energy_error_norm);
fprintf('  Relative energy error         : %.3e\n\n',relative_energy_error);

fprintf('Lame benchmark quantity at inner arc, theta=45 deg\n');
fprintf('  u_r numerical                 : %.6e m\n',ur45);
fprintf('  u_r exact                     : %.6e m\n',ur45_exact);
fprintf('  Relative displacement error   : %.3e\n\n',relative_inner_displacement_error);

fprintf('Point displacement probe at A = (Ri,0)\n');
fprintf('  Coordinate (x,y)              : (%.6f, %.6f) m\n',xA,yA);
fprintf('  u_A numerical                 : %+.12e m\n',uA_num);
fprintf('  u_A exact                     : %+.12e m\n',uA_exact);
fprintf('  Relative error in u_A         : %.6e\n\n',rel_err_uA);

fprintf('Point displacement probe at B = (0,Ri)\n');
fprintf('  Coordinate (x,y)              : (%.6f, %.6f) m\n',xB,yB);
fprintf('  v_B numerical                 : %+.12e m\n',vB_num);
fprintf('  v_B exact                     : %+.12e m\n',vB_exact);
fprintf('  Relative error in v_B         : %.6e\n\n',rel_err_vB);


fprintf('Timing and automatic verification\n');
fprintf('  Assembly time                 : %.4f s\n',assembly_time);
fprintf('  Solve time                    : %.4f s\n',solve_time);
fprintf('  Recovery/error time           : %.4f s\n',recovery_time);
fprintf('  Core time                     : %.4f s\n',core_time);


%% 9. Visualisation
% PlotResults(case_label,Ri,Ro,node_xy,element_node,element_type,gp, ...
%     x_plot,y_plot,u_plot,v_plot,sxx_plot,syy_plot,txy_plot,Ucoef,Vcoef, ...
%     node_ab,is_patch,p_inner);

PlotResults(case_label,Ri,Ro,node_xy,element_node,element_type,gp, ...
    x_plot,y_plot,u_plot,v_plot,sxx_smooth,syy_smooth,txy_smooth,Ucoef,Vcoef, ...
    node_ab,is_patch,p_inner);

results = struct('case_name',benchmark_case,'element_type',element_type, ...
    'node_xy',node_xy,'element_node',element_node,'U',Ucoef,'V',Vcoef, ...
    'rel_L2_u',rel_L2_u,'rel_L2_v',rel_L2_v, ...
    'rel_L2_stress',rel_L2_stress,'relative_energy_error',relative_energy_error, ...
    'relative_area_error',relative_area_error, ...
    'maximum_fem_arc_error',maximum_fem_arc_error, ...
    'algebraic_residual',algebraic_residual,'patch_pass',patch_pass);

%% ========================================================================
function [node_ab,node_xy,element_node] = Create_QuarterAnnulusMesh(Ri,Ro,mx,my,~)
% Structured Q4 mesh: four corner nodes per element.
na=mx+1; nb=my+1; id=zeros(nb,na); node_ab=zeros(na*nb,2); n=0;
for jb=1:nb
    for ia=1:na
        n=n+1; id(jb,ia)=n;
        node_ab(n,:)=[(ia-1)/mx,(jb-1)/my];
    end
end
element_node=zeros(mx*my,4); e=0;
for ey=1:my
    for ex=1:mx
        e=e+1;
        element_node(e,:)=[id(ey,ex),id(ey,ex+1), ...
            id(ey+1,ex+1),id(ey+1,ex)];
    end
end
[x,y]=NURBS_QuarterAnnulus(node_ab(:,1),node_ab(:,2),Ri,Ro);
node_xy=[x,y];
end

function [x,y,dxda,dxdb,dyda,dydb] = NURBS_QuarterAnnulus(a,b,Ri,Ro)
w=1/sqrt(2);
B0=(1-b).^2; B1=2*b.*(1-b); B2=b.^2;
dB0=-2*(1-b); dB1=2-4*b; dB2=2*b;
W=B0+w*B1+B2; dW=dB0+w*dB1+dB2;
nx=B0+w*B1; ny=w*B1+B2;
dnx=dB0+w*dB1; dny=w*dB1+dB2;
cx=nx./W; cy=ny./W;
dcx=(dnx.*W-nx.*dW)./W.^2;
dcy=(dny.*W-ny.*dW)./W.^2;
r=Ri+(Ro-Ri)*a; dr=Ro-Ri;
x=r.*cx; y=r.*cy;
if nargout>2
    dxda=dr*cx; dyda=dr*cy;
    dxdb=r.*dcx; dydb=r.*dcy;
end
end

function [N,dNdxi,dNdeta] = FEM_ShapeFunction(~,xi,eta)
% Bilinear Q4 interpolation; fixed for this standalone file.
N=0.25*[(1-xi)*(1-eta),(1+xi)*(1-eta), ...
    (1+xi)*(1+eta),(1-xi)*(1+eta)];
dNdxi=0.25*[-(1-eta),(1-eta),(1+eta),-(1+eta)];
dNdeta=0.25*[-(1-xi),-(1+xi),(1+xi),(1-xi)];
end

function [gp,gw] = Gauss_Legendre(ng)
if ~isscalar(ng) || ng~=round(ng) || ng<1 || ng>9
    error('ng must be an integer between 1 and 9.');
end
if ng==1, gp=0; gw=2; return, end
k=(1:ng-1)'; beta=k./sqrt(4*k.^2-1);
Jg=diag(beta,1)+diag(beta,-1); [V,D]=eig(Jg);
[gp,id]=sort(diag(D)); V=V(:,id); gw=2*(V(1,:)'.^2);
end

function [xi,eta,tangent_direction] = Edge_NaturalCoordinate(side,s)
switch side
    case 1, xi=s;  eta=-1; tangent_direction=1;
    case 2, xi=1;  eta=s;  tangent_direction=2;
    case 3, xi=s;  eta=1;  tangent_direction=1;
    case 4, xi=-1; eta=s;  tangent_direction=2;
    otherwise, error('Invalid element side.');
end
end

function traction = BoundaryTraction(~,~,normal,Cm,~,eps_x,eps_y,gam_xy,p_inner)
traction=-p_inner*normal;
end

function [u,v,stress] = ExactSolution(x,y,Cm,~,eps_x,eps_y,gam_xy,E,nu,Ri,Ro,pi_,po_)
r=hypot(x,y); c=x./r; s=y./r;
A=(pi_*Ri^2-po_*Ro^2)/(Ro^2-Ri^2);
B=Ri^2*Ro^2*(pi_-po_)/(Ro^2-Ri^2);
ur=((1-nu)*A.*r+(1+nu)*B./r)/E;
u=ur.*c; v=ur.*s;
srr=A-B./r.^2; stt=A+B./r.^2;
sxx=srr.*c.^2+stt.*s.^2;
syy=srr.*s.^2+stt.*c.^2;
txy=(srr-stt).*s.*c;
stress=[sxx(:).';syy(:).';txy(:).'];
if isscalar(x), stress=stress(:,1); end
end

function out = Integrated_ErrorMeasures(node_xy,element_node,element_type,gp,gw,Cm,U,V,benchmark_case,eps_x,eps_y,gam_xy,E,nu,Ri,Ro,pi_,po_,t)
out.eu=0; out.nu=0; out.ev=0; out.nv=0;
out.es=0; out.ns=0; out.ee=0; out.ne=0;
for e=1:size(element_node,1)
    conn=element_node(e,:); xe=node_xy(conn,1); ye=node_xy(conn,2);
    for ig=1:numel(gp)
        for jg=1:numel(gp)
            [N,dNdxi,dNdeta]=FEM_ShapeFunction(element_type,gp(ig),gp(jg));
            J=[dNdxi*xe,dNdxi*ye;dNdeta*xe,dNdeta*ye];
            detJ=det(J); dNxy=J\[dNdxi;dNdeta];
            x=N*xe; y=N*ye; un=N*U(conn); vn=N*V(conn);
            strain_n=[dNxy(1,:)*U(conn);dNxy(2,:)*V(conn); ...
                dNxy(2,:)*U(conn)+dNxy(1,:)*V(conn)];
            stress_n=Cm*strain_n;
            [ue,ve,stress_e]=ExactSolution(x,y,Cm,benchmark_case,eps_x,eps_y, ...
                gam_xy,E,nu,Ri,Ro,pi_,po_);
            strain_e=Cm\stress_e;
            W=gw(ig)*gw(jg)*detJ*t;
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

function [xp,yp,up,vp,sxxp,syyp,txyp] = Recover_ContinuousFields(Ri,Ro,mx,my,npa,npb,node_xy,element_node,element_type,Cm,U,V)
avec=linspace(0,1,npa); bvec=linspace(0,1,npb);
xp=zeros(npb,npa); yp=xp; up=xp; vp=xp; sxxp=xp; syyp=xp; txyp=xp;
for jb=1:npb
    for ia=1:npa
        [e,xi,eta]=ElementAtParam(avec(ia),bvec(jb),mx,my);
        conn=element_node(e,:); xe=node_xy(conn,1); ye=node_xy(conn,2);
        [N,dNdxi,dNdeta]=FEM_ShapeFunction(element_type,xi,eta);
        J=[dNdxi*xe,dNdxi*ye;dNdeta*xe,dNdeta*ye];
        dNxy=J\[dNdxi;dNdeta]; Ue=U(conn); Ve=V(conn);
        xp(jb,ia)=N*xe; yp(jb,ia)=N*ye;
        up(jb,ia)=N*Ue; vp(jb,ia)=N*Ve;
        strain=[dNxy(1,:)*Ue;dNxy(2,:)*Ve; ...
            dNxy(2,:)*Ue+dNxy(1,:)*Ve];
        stress=Cm*strain;
        sxxp(jb,ia)=stress(1); syyp(jb,ia)=stress(2); txyp(jb,ia)=stress(3);
    end
end
end

function [sxxp,syyp,txyp] = Recover_AveragedStresses( ...
    mx,my,npa,npb,node_xy,element_node,element_type,Cm,U,V)

nnode = size(node_xy,1);
nelem = size(element_node,1);

stress_sum = zeros(nnode,3);
stress_count = zeros(nnode,1);

% Q4 natural coordinates at element corner nodes
natural_nodes = [-1,-1;
                  1,-1;
                  1, 1;
                 -1, 1];

%% Step 1: Evaluate stresses at element corner nodes

for e = 1:nelem

    conn = element_node(e,:);

    xe = node_xy(conn,1);
    ye = node_xy(conn,2);

    Ue = U(conn);
    Ve = V(conn);

    for k = 1:4

        xi  = natural_nodes(k,1);
        eta = natural_nodes(k,2);

        [~,dNdxi,dNdeta] = ...
            FEM_ShapeFunction(element_type,xi,eta);

        J = [dNdxi*xe,  dNdxi*ye;
             dNdeta*xe, dNdeta*ye];

        dNxy = J\[dNdxi;dNdeta];

        strain = [dNxy(1,:)*Ue;
                  dNxy(2,:)*Ve;
                  dNxy(2,:)*Ue+dNxy(1,:)*Ve];

        stress = Cm*strain;

        id = conn(k);

        stress_sum(id,:) = stress_sum(id,:) + stress.';
        stress_count(id) = stress_count(id) + 1;

    end
end

%% Step 2: Average stresses at shared nodes

stress_avg = stress_sum ./ stress_count;

%% Step 3: Interpolate averaged nodal stresses

avec = linspace(0,1,npa);
bvec = linspace(0,1,npb);

sxxp = zeros(npb,npa);
syyp = zeros(npb,npa);
txyp = zeros(npb,npa);

for jb = 1:npb
    for ia = 1:npa

        [e,xi,eta] = ElementAtParam( ...
            avec(ia),bvec(jb),mx,my);

        conn = element_node(e,:);

        N = FEM_ShapeFunction(element_type,xi,eta);

        stress_plot = N*stress_avg(conn,:);

        sxxp(jb,ia) = stress_plot(1);
        syyp(jb,ia) = stress_plot(2);
        txyp(jb,ia) = stress_plot(3);

    end
end

end

function [e,xi,eta] = ElementAtParam(a,b,mx,my)
ex=min(max(floor(a*mx)+1,1),mx);
ey=min(max(floor(b*my)+1,1),my);
e=(ey-1)*mx+ex;
xi=min(max(2*(a-(ex-1)/mx)*mx-1,-1),1);
eta=min(max(2*(b-(ey-1)/my)*my-1,-1),1);
end

function [max_arc_error,min_nurbs_detJ] = GeometryDiagnostics(Ri,Ro,mx,my,element_type,node_xy,element_node,gp)
max_arc_error=0;
for side=[2,4]
    if side==2, eset=mx:mx:mx*my; radius=Ro; else, eset=1:mx:mx*my; radius=Ri; end
    for e=eset
        conn=element_node(e,:); xe=node_xy(conn,1); ye=node_xy(conn,2);
        for s=linspace(-1,1,41)
            [xi,eta]=Edge_NaturalCoordinate(side,s);
            N=FEM_ShapeFunction(element_type,xi,eta);
            max_arc_error=max(max_arc_error,abs(hypot(N*xe,N*ye)-radius));
        end
    end
end
min_nurbs_detJ=inf;
for ey=1:my
    for ex=1:mx
        for ig=1:numel(gp)
            for jg=1:numel(gp)
                a=((ex-1)+0.5*(gp(ig)+1))/mx;
                b=((ey-1)+0.5*(gp(jg)+1))/my;
                [~,~,dxda,dxdb,dyda,dydb]=NURBS_QuarterAnnulus(a,b,Ri,Ro);
                min_nurbs_detJ=min(min_nurbs_detJ,dxda*dydb-dxdb*dyda);
            end
        end
    end
end
end


function PlotResults(case_label,Ri,Ro,node_xy,element_node,element_type,gp,xp,yp,up,vp,sxx,syy,txy,U,V,node_ab,is_patch,p_inner)
outline=[0.15,0.15,0.15];
axis_fontsize = 20;
colorbar_fontsize = 20;
label_fontsize = 20;
title_fontsize = 16;

figure('Color','w','Name','FEM displacement contours');
disp_fields = {up,vp};
disp_titles = {'u [m]','v [m]'};

for k = 1:2

    subplot(1,2,k);

    surf(xp,yp,zeros(size(xp)),disp_fields{k}, ...
        'EdgeColor','none','FaceColor','interp');

    view(2);
    axis equal tight;
    box on;
    hold on;

    PlotExactBoundary(Ri,Ro,'k',0.8);

    set(gca,'FontSize',axis_fontsize);

    xlabel('x [m]','FontSize',label_fontsize);
    ylabel('y [m]','FontSize',label_fontsize);
    title(disp_titles{k},'FontSize',title_fontsize);

    colormap(gca,jet(256));

    cb = colorbar;
    cb.FontSize = colorbar_fontsize;

end

sgtitle(['FEM ',upper(element_type),' displacement: ',strrep(case_label,'_',' ')]);


figure('Color','w','Name','Raw FEM stress contours');
fields={sxx,syy,txy}; names={'\sigma_{xx} [Pa]','\sigma_{yy} [Pa]','\tau_{xy} [Pa]'};

% Common colorbar range [Pa]
stress_clim = [-1000, 2000;    % Stress XX
               -1000, 2000;    % Stress YY
               -1500,    0];   % Shear stress XY

% Common colorbar tick intervals
stress_ticks = {-1000:500:2000, ...
                -1000:500:2000, ...
                -1500:250:0};

for k=1:3
    subplot(1,3,k); surf(xp,yp,zeros(size(xp)),fields{k},'EdgeColor','none','FaceColor','interp');
    view(2); axis equal tight; box on; hold on;

   PlotExactBoundary(Ri,Ro,'k',0.7);

    % Axis formatting
    set(gca,'FontSize',axis_fontsize);
    xlabel('x [m]','FontSize',label_fontsize);
    ylabel('y [m]','FontSize',label_fontsize);
    title(names{k},'FontSize',title_fontsize);

     % Fixed colormap and colorbar range
    colormap(gca,jet(256));
    clim(stress_clim(k,:));
     % Colorbar formatting
    cb = colorbar;
    cb.FontSize = colorbar_fontsize;
    cb.Ticks = stress_ticks{k};

end
sgtitle(['Direct B d_e stress: ',upper(element_type)]);

umax=max(hypot(U,V)); if umax>0, scale=0.15*(Ro-Ri)/umax; else, scale=1; end
figure('Color','w','Name','FEM mesh and deformation');
subplot(1,2,1); Plot_FEMMesh(node_xy,element_node,element_type,outline,'-',1.0); hold on;
PlotExactBoundary(Ri,Ro,[0.85,0.1,0.1],1.4); Plot_ElementGaussPoints(node_xy,element_node,element_type,gp);
plot(node_xy(:,1),node_xy(:,2),'ko','MarkerFaceColor','w','MarkerSize',4); axis equal tight; title('Mesh, Gauss points and exact NURBS boundary'); xlabel('x [m]'); ylabel('y [m]');
subplot(1,2,2); Plot_FEMMesh(node_xy,element_node,element_type,[0.65,0.65,0.65],'--',0.8); hold on;
Plot_FEMMesh(node_xy+scale*[U,V],element_node,element_type,[0,0.3,0.8],'-',1.2); axis equal tight;
title(sprintf('Deformed mesh, scale = %.3g',scale)); xlabel('x [m]'); ylabel('y [m]');

figure('Color','w','Name','Boundary conditions');
PlotExactBoundary(Ri,Ro,'k',1.4); hold on; axis equal; grid on;
ib=find(abs(node_ab(:,1))<1e-12); bot=find(abs(node_ab(:,2))<1e-12); top=find(abs(node_ab(:,2)-1)<1e-12);
plot(node_xy(ib,1),node_xy(ib,2),'r-','LineWidth',3); plot(node_xy(bot,1),node_xy(bot,2),'bv'); plot(node_xy(top,1),node_xy(top,2),'b>');
title(sprintf('Lame cylinder: p_i=%.3g Pa; symmetry on radial edges',p_inner));
xlabel('x [m]'); ylabel('y [m]'); xlim([-0.15,Ro+0.15]); ylim([-0.15,Ro+0.15]);
end

function Plot_FEMMesh(xy,element_node,element_type,color,style,width)
% Evaluate every edge with the fixed bilinear Q4 shape functions.
% For Q4, two samples reproduce each straight isoparametric edge.
ns=2;
svec=linspace(-1,1,ns);
for e=1:size(element_node,1)
    conn=element_node(e,:); xe=xy(conn,1); ye=xy(conn,2);
    for side=1:4
        xedge=zeros(size(svec)); yedge=xedge;
        for k=1:numel(svec)
            [xi,eta]=Edge_NaturalCoordinate(side,svec(k));
            N=FEM_ShapeFunction(element_type,xi,eta);
            xedge(k)=N*xe; yedge(k)=N*ye;
        end
        plot(xedge,yedge,'Color',color,'LineStyle',style,'LineWidth',width); hold on;
    end
end
end

function Plot_ElementGaussPoints(node_xy,element_node,element_type,gp)
for e=1:size(element_node,1)
    conn=element_node(e,:); xe=node_xy(conn,1); ye=node_xy(conn,2);
    for i=1:numel(gp)
        for j=1:numel(gp)
            N=FEM_ShapeFunction(element_type,gp(i),gp(j));
            plot(N*xe,N*ye,'.','Color',[0.1,0.55,0.1],'MarkerSize',8);
        end
    end
end
end

function PlotExactBoundary(Ri,Ro,color,width)
theta=linspace(0,pi/2,241);
plot(Ri*cos(theta),Ri*sin(theta),'Color',color,'LineWidth',width); hold on;
plot(Ro*cos(theta),Ro*sin(theta),'Color',color,'LineWidth',width);
plot([Ri,Ro],[0,0],'Color',color,'LineWidth',width);
plot([0,0],[Ri,Ro],'Color',color,'LineWidth',width);
end

function value = ternary(condition,true_value,false_value)
if condition, value=true_value; else, value=false_value; end
end
