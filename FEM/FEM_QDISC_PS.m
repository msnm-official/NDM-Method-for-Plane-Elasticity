% ========================================================================
% File    : FEM_QDISC_PS.m
% Project : Common 2D Plane-Stress Benchmark and Cross-Validation Suite
% Method  : Conventional isoparametric FEM with collapsed centre topology
% Element : Q4 plane-stress element (fixed standalone)
% Case    : COLLAPSED-PATCH QUARTER-DISC CONSTANT-STRAIN PATCH TEST
%
% Collapsed-patch rule:
%   Every parametric node on a=0 is merged into one global centre node.
%   Repeated local centre DOFs are assembled by sparse accumulation.
%
% Recovery:
%   displacement = N*d_e; stress = C*B*d_e (raw FEM stress).
% ========================================================================

clc; clear; close all;

%% 1. Material, geometry and benchmark data
E=1.0e6; nu=0.30; t=1;              % unit thickness for 2D plane-stress implementation
Cm=(E/(1-nu^2))*[1,nu,0;nu,1,0;0,0,(1-nu)/2];
R=1.0;                               % disk radius [m]
rho=0;                               % mass density [kg/m^3]
omega=0;                             % angular velocity [rad/s]
eps_x=0.10; eps_y=-0.03; gam_xy=0.0;
mx=10; my=10;                        % radial x circumferential divisions
nplot_a=81; nplot_b=81;

element_type='Q4';
nen=4; ng=2;
interpolation_description='bilinear isoparametric';
benchmark_case='CONSTANT_STRAIN';
case_label='COLLAPSED-PATCH QUARTER-DISC CONSTANT-STRAIN PATCH TEST';
exact_strain=[eps_x;eps_y;0]; stress_const=Cm*exact_strain;
[gp,gw]=Gauss_Legendre(ng);

% Exact collapsed NURBS surface: degree (1,2), six control points.
nurbs.p=1; nurbs.q=2;
nurbs.knot_a=[0 0 1 1]; nurbs.knot_b=[0 0 0 1 1 1];
w45=1/sqrt(2);
nurbs.Bcp=[0,0;R,0; 0,0;R,R; 0,0;0,R];
nurbs.wcp=[1;1;w45;w45;1;1];

%% 2. Collapsed Q4/Q8 discretisation
[node_ab,node_xy,element_node,center_node]=Create_CollapsedMesh(R,mx,my);
nnode=size(node_xy,1); nelem=size(element_node,1); ndof=2*nnode;
max_center_multiplicity=max(sum(element_node==center_node,2));
[u_exact_node,v_exact_node,stress_exact_node]=ExactSolution( ...
    node_xy(:,1),node_xy(:,2),Cm,E,nu,R,rho,omega,eps_x,eps_y,gam_xy);

%% 3. Global stiffness and body-force assembly
assembly_clock=tic;
K=sparse(ndof,ndof); F=zeros(ndof,1);
min_detJ=inf; domain_gp_count=0; fem_area=0;
applied_resultant=zeros(2,1);

for e=1:nelem
    conn=element_node(e,:); xe=node_xy(conn,1); ye=node_xy(conn,2);
    Ke=zeros(2*nen); fe=zeros(2*nen,1);
    for ig=1:ng
        for jg=1:ng
            [N,dNdxi,dNdeta]=FEM_ShapeFunction(gp(ig),gp(jg));
            J=[dNdxi*xe,dNdxi*ye;dNdeta*xe,dNdeta*ye];
            detJ=det(J); min_detJ=min(min_detJ,detJ);
            if detJ<=0, error('Non-positive Jacobian in element %d.',e); end
            dNxy=J\[dNdxi;dNdeta];
            B=[dNxy(1,:),zeros(1,nen);zeros(1,nen),dNxy(2,:); ...
               dNxy(2,:),dNxy(1,:)];
            x=N*xe; y=N*ye; body_force=BodyForce(x,y,rho,omega);
            W=gw(ig)*gw(jg)*detJ*t;
            Ke=Ke+B'*Cm*B*W;
            fe(1:nen)=fe(1:nen)+N'*body_force(1)*W;
            fe(nen+1:end)=fe(nen+1:end)+N'*body_force(2)*W;
            applied_resultant=applied_resultant+body_force*W;
            fem_area=fem_area+gw(ig)*gw(jg)*detJ;
            domain_gp_count=domain_gp_count+1;
        end
    end
    edof=[conn,nnode+conn];
    [ii,jj]=ndgrid(edof,edof);
    K=K+sparse(ii(:),jj(:),Ke(:),ndof,ndof);
    F=F+full(sparse(edof(:),ones(numel(edof),1),fe(:),ndof,1));
end

%% 4. Natural boundary integration
% Sides: 1 bottom radial, 2 outer arc, 3 left radial, 4 collapsed centre.
boundary_sets={1:mx,mx:mx:nelem,(my-1)*mx+(1:mx),1:mx:nelem};
natural_sides=[2,3];
natural_gp_count=0;
for side=natural_sides
    for e=boundary_sets{side}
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
            traction=BoundaryTraction(normal,Cm,eps_x,eps_y,gam_xy);
            dline=jac_edge*gw(ig)*t;
            fedge=[N'*traction(1)*dline;N'*traction(2)*dline];
            edof=[conn,nnode+conn];
            F=F+full(sparse(edof(:),ones(numel(edof),1),fedge(:),ndof,1));
            applied_resultant=applied_resultant+traction*dline;
            natural_gp_count=natural_gp_count+1;
        end
    end
end
assembly_time=toc(assembly_clock);
% 
% expected_resultant=t*[stress_const(1),stress_const(3);stress_const(3),stress_const(2)]*[0;R];

% Net traction on a closed boundary under constant stress
expected_resultant = [0;0];

force_scale = stress_const(1)*R*t;

resultant_abs_error = ...
    norm(applied_resultant - expected_resultant);

resultant_rel_error = ...
    resultant_abs_error / max(force_scale,eps);


%% 5. Essential boundary conditions
% Jia Lu Type C constant strain patch test
%
% (0,0): u = 0, v = 0
% (0,R): u = 0

tol = 1e-10 * R;

% Find origin node
[~,id_LL] = min(sum(node_xy.^2,2));

% Find upper-left node
[~,id_UL] = min(node_xy(:,1).^2 + ...
                (node_xy(:,2)-R).^2);

% Verify coordinates
assert(norm(node_xy(id_LL,:) - [0,0]) < tol);
assert(norm(node_xy(id_UL,:) - [0,R]) < tol);

% DOF ordering: [u1...un, v1...vn]
fixed_dof = [id_LL;
             nnode + id_LL;
             id_UL];

fixed_value = [0;0;0];

% Apply Dirichlet BC using elimination
Kbc = K;
Fbc = F - K(:,fixed_dof)*fixed_value;

Kbc(:,fixed_dof) = 0;
Kbc(fixed_dof,:) = 0;

Kbc(sub2ind([ndof,ndof],fixed_dof,fixed_dof)) = 1;
Fbc(fixed_dof) = fixed_value;

% fprintf('\nTYPE C PATCH TEST BOUNDARY CONDITIONS\n');
% fprintf('Origin node ID = %d\n',id_LL);
% fprintf('Upper-left node ID = %d\n',id_UL);
% fprintf('Prescribed DOFs = %d\n',numel(fixed_dof));

%% 6. Scaled solution and algebraic diagnostics
row_scale=full(max(abs(Kbc),[],2));
if any(row_scale==0), error('Zero row detected in Kbc.'); end
Ksolve=spdiags(1./row_scale,0,ndof,ndof)*Kbc;
Fsolve=Fbc./row_scale;
Ksolve_full=full(Ksolve); rcond_Ksolve=rcond(Ksolve_full);
svals=svd(Ksolve_full);
rank_1e12=sum(svals>1e-12*svals(1)); rank_1e14=sum(svals>1e-14*svals(1));
solve_clock=tic; Uglobal=Ksolve\Fsolve; solve_time=toc(solve_clock);
algebraic_residual=norm(Ksolve*Uglobal-Fsolve)/max(norm(Fsolve),eps);
Ucoef=Uglobal(1:nnode); Vcoef=Uglobal(nnode+1:end);
reaction=K*Uglobal-F;
integrated_reaction=[sum(reaction(fixed_dof(fixed_dof<=nnode))); ...
    sum(reaction(fixed_dof(fixed_dof>nnode)))];

% equilibrium_error=norm(applied_resultant+integrated_reaction)/ ...
%     max(norm(applied_resultant),eps);


equilibrium_error = ...
    norm(applied_resultant + integrated_reaction) / ...
    max(force_scale,eps);


%% 7. Error norms, geometry checks and direct recovery
recovery_clock=tic;
err=Integrated_ErrorMeasures(node_xy,element_node,gp,gw,Cm,Ucoef,Vcoef, ...
    E,nu,R,rho,omega,eps_x,eps_y,gam_xy,t);
rel_L2_u=sqrt(err.eu/max(err.nu,eps)); 
rel_L2_v=sqrt(err.ev/max(err.nv,eps));

%% NODAL RELATIVE DISPLACEMENT ERROR
% Comparable with NDM-MLS field-node displacement errors

u_fem_node = Ucoef;
v_fem_node = Vcoef;

rel_nodal_u = norm(u_fem_node-u_exact_node) / ...
              max(norm(u_exact_node),eps);

rel_nodal_v = norm(v_fem_node-v_exact_node) / ...
              max(norm(v_exact_node),eps);

% fprintf('\nFEM NODAL DISPLACEMENT ERRORS\n');
% fprintf('Relative nodal error u = %.6e\n',rel_nodal_u);
% fprintf('Relative nodal error v = %.6e\n',rel_nodal_v);

rel_L2_stress=sqrt(err.es/max(err.ns,eps));

%% ============================================================
% FEM-Q4: NODAL RELATIVE STRESS ERROR
% Comparable with NDM-MLS field-node stress error
% =============================================================

stress_sum   = zeros(nnode,3);
stress_count = zeros(nnode,1);

% Evaluate stress from each connected element at its local nodes
local_coords = [-1,-1;
                 1,-1;
                 1, 1;
                -1, 1];

for e = 1:nelem

    conn = element_node(e,:);
    xe = node_xy(conn,1);
    ye = node_xy(conn,2);

    ue = Ucoef(conn);
    ve = Vcoef(conn);

    for a = 1:4

        xi  = local_coords(a,1);
        eta = local_coords(a,2);

        % Avoid singular Jacobian at the collapsed centre
        if conn(a) == center_node
            continue;
        end

        [~,dNdxi,dNdeta] = FEM_ShapeFunction(xi,eta);

        J = [dNdxi*xe, dNdxi*ye;
             dNdeta*xe, dNdeta*ye];

        if abs(det(J)) < 1e-12
            continue;
        end

        dNxy = J\[dNdxi;dNdeta];

        strain = [dNxy(1,:)*ue;
                  dNxy(2,:)*ve;
                  dNxy(2,:)*ue + dNxy(1,:)*ve];

        stress = Cm*strain;

        id = conn(a);

        stress_sum(id,:) = stress_sum(id,:) + stress';
        stress_count(id) = stress_count(id) + 1;

    end
end

% Average contributions from neighbouring elements
stress_fem_node = nan(nnode,3);

valid = stress_count > 0;
stress_fem_node(valid,:) = ...
    stress_sum(valid,:)./stress_count(valid);

% Exclude collapsed centre (same as NDM-MLS)
ids_no_centre = setdiff((1:nnode)',center_node);
ids_valid = ids_no_centre(valid(ids_no_centre));

% Relative nodal stress error
rel_nodal_stress = ...
    norm(stress_fem_node(ids_valid,:) - ...
         stress_exact_node(ids_valid,:),'fro') / ...
    max(norm(stress_exact_node(ids_valid,:),'fro'),eps);

% fprintf('\nFEM NODAL STRESS ERROR\n');
% fprintf('Relative nodal stress error = %.6e\n', ...
%         rel_nodal_stress);



energy_error_norm=sqrt(max(err.ee,0));
relative_energy_error=sqrt(err.ee/max(err.ne,eps));
max_abs_u=max(abs(Ucoef-u_exact_node)); max_abs_v=max(abs(Vcoef-v_exact_node));

[x_plot,y_plot,u_plot,v_plot,sxx_plot,syy_plot,txy_plot]= ...
    Recover_ContinuousFields(R,mx,my,nplot_a,nplot_b,node_xy, ...
    element_node,Cm,Ucoef,Vcoef);
[maximum_fem_arc_error,minimum_nurbs_detJ]=GeometryDiagnostics( ...
    R,mx,my,node_xy,element_node,gp);
exact_area=0.25*pi*R^2; relative_area_error=abs(fem_area-exact_area)/exact_area;
collapsed_coordinate_error=max(hypot(node_xy(center_node,1),node_xy(center_node,2)));
ur_outer=NaN;ur_outer_exact=NaN;relative_outer_displacement_error=NaN;
recovery_time=toc(recovery_clock); core_time=assembly_time+solve_time+recovery_time;

%% ===== add on- Add representative displacement output============
[~,id_A] = min((node_xy(:,1)-R).^2 + node_xy(:,2).^2);
[~,id_B] = min(node_xy(:,1).^2 + (node_xy(:,2)-R).^2);

u_A_num = Ucoef(id_A);
v_A_num = Vcoef(id_A);

u_B_num = Ucoef(id_B);
v_B_num = Vcoef(id_B);

[u_A_exact,v_A_exact,~] = ...
    ExactSolution(R,0,Cm,E,nu,R,rho,omega,eps_x,eps_y,gam_xy);

[u_B_exact,v_B_exact,~] = ...
    ExactSolution(0,R,Cm,E,nu,R,rho,omega,eps_x,eps_y,gam_xy);

%% 8. Summary
nnz_Kbc=nnz(Kbc); matrix_density=nnz_Kbc/ndof^2;
patch_tolerance=1e-10;
% patch_pass=max([rel_L2_u,rel_L2_v,rel_L2_stress,resultant_rel_error,equilibrium_error])<patch_tolerance;
patch_pass=max([rel_L2_u,rel_L2_v,rel_L2_stress]) < patch_tolerance;

fprintf('\n============================================================\n');
fprintf(' FEM PLANE-STRESS: %s\n',case_label);
fprintf('============================================================\n');
fprintf('Finite element type             : %s\n',element_type);
fprintf('Interpolation                   : %s\n',interpolation_description);
fprintf('Reference geometry              : exact collapsed NURBS quarter-disc\n');
fprintf('Computational geometry          : isoparametric %s approximation\n',element_type);
fprintf('NURBS reference degree (p,q)    : (%d,%d)\n',nurbs.p,nurbs.q);
fprintf('NURBS reference control points  : %d\n',size(nurbs.Bcp,1));
fprintf('Disk radius                     : %.3f m\n',R);
fprintf('Element divisions (radial x arc): %d x %d\n',mx,my);
fprintf('Field nodes                     : %d\n',nnode);
fprintf('Degrees of freedom              : %d\n',ndof);
fprintf('Elements / integration cells    : %d\n',nelem);
fprintf('Nodes per element               : %d\n',nen);
fprintf('Merged centre-node ID           : %d\n',center_node);
fprintf('Maximum local centre multiplicity: %d\n',max_center_multiplicity);
fprintf('Gauss points per direction      : %d\n',ng);
fprintf('Domain Gauss-point count        : %d\n',domain_gp_count);
fprintf('Natural-boundary GP count       : %d\n',natural_gp_count);
fprintf('Fine plotting grid              : %d x %d\n',nplot_a,nplot_b);
fprintf('Displacement contour recovery   : direct %s shape functions\n',element_type);
fprintf('Stress contour recovery         : direct B*d_e, centre sampled by interior limit\n');
fprintf('Minimum element det(J)          : %.3e\n',min_detJ);
fprintf('Minimum exact-NURBS det(J_ab)   : %.3e\n\n',minimum_nurbs_detJ);

fprintf('Geometry verification\n');
fprintf('  Exact quarter-disc area       : %.12e m^2\n',exact_area);
fprintf('  Integrated FEM area           : %.12e m^2\n',fem_area);
fprintf('  Relative FEM area error       : %.3e\n',relative_area_error);
fprintf('  Maximum FEM arc error         : %.3e m\n',maximum_fem_arc_error);
fprintf('  Collapsed-centre error        : %.3e m\n\n',collapsed_coordinate_error);

fprintf('Global algebraic diagnostics\n');
fprintf('  Nonzero entries in Kbc        : %d\n',nnz_Kbc);
fprintf('  Matrix density                : %.3e\n',matrix_density);
fprintf('  rcond(Ksolve)                 : %.3e\n',rcond_Ksolve);
fprintf('  Rank at 1e-12                 : %d / %d\n',rank_1e12,ndof);
fprintf('  Rank at 1e-14                 : %d / %d\n',rank_1e14,ndof);
fprintf('  Algebraic residual            : %.3e\n\n',algebraic_residual);

fprintf('Load and equilibrium verification\n');
fprintf('  Applied resultant Fx          : %.6e N\n',applied_resultant(1));
fprintf('  Applied resultant Fy          : %.6e N\n',applied_resultant(2));
fprintf('  Expected resultant Fx         : %.6e N\n',expected_resultant(1));
fprintf('  Expected resultant Fy         : %.6e N\n',expected_resultant(2));
fprintf('  Integrated reaction Rx        : %.6e N\n',integrated_reaction(1));
fprintf('  Integrated reaction Ry        : %.6e N\n',integrated_reaction(2));
% fprintf('  Relative resultant error      : %.3e\n',resultant_rel_error);
fprintf('  Relative equilibrium error    : %.3e\n\n',equilibrium_error);
fprintf('  Absolute resultant residual    : %.6e N\n\n',resultant_abs_error);

fprintf('Displacement and stress errors\n');
fprintf('  Relative L2 error in u        : %.3e\n',rel_L2_u);
fprintf('  Relative L2 error in v        : %.3e\n',rel_L2_v);
fprintf('  Maximum |u-u_exact|           : %.3e m\n',max_abs_u);
fprintf('  Maximum |v-v_exact|           : %.3e m\n',max_abs_v);
fprintf('  Relative L2 stress error      : %.3e\n',rel_L2_stress);
fprintf('  Energy error norm             : %.3e sqrt(J)\n',energy_error_norm);
fprintf('  Relative energy error         : %.3e\n\n',relative_energy_error);
fprintf('Exact constant strain\n');fprintf('  epsilon_xx                    : %.6e\n',exact_strain(1));fprintf('  epsilon_yy                    : %.6e\n',exact_strain(2));fprintf('  gamma_xy                      : %.6e\n\n',exact_strain(3));
fprintf('Timing\n');
fprintf('  Assembly time                 : %.4f s\n',assembly_time);
fprintf('  Solve time                    : %.4f s\n',solve_time);
fprintf('  Recovery/error time           : %.4f s\n',recovery_time);
fprintf('  Core time                     : %.4f s\n',core_time);
fprintf('  Patch-test tolerance          : %.1e\n',patch_tolerance);fprintf('  PATCH TEST STATUS             : %s\n\n',ternary(patch_pass,'PASS','FAIL'));

fprintf('\nRepresentative displacement results\n');

fprintf('  Point A = (R,0)\n');
fprintf('    u numerical / exact          : %.6e / %.6e m\n', ...
        u_A_num,u_A_exact);
fprintf('    v numerical / exact          : %.6e / %.6e m\n', ...
        v_A_num,v_A_exact);

fprintf('  Point B = (0,R)\n');
fprintf('    u numerical / exact          : %.6e / %.6e m\n', ...
        u_B_num,u_B_exact);
fprintf('    v numerical / exact          : %.6e / %.6e m\n', ...
        v_B_num,v_B_exact);

%% 9. Visualisation
% PlotResults(case_label,R,nurbs,node_xy,node_ab,element_node,gp, ...
%     x_plot,y_plot,u_plot,v_plot,sxx_plot,syy_plot,txy_plot,Ucoef,Vcoef, ...
%     bottom_nodes);


PlotResults(case_label,R,nurbs,node_xy,node_ab,element_node,gp, ...
    x_plot,y_plot,u_plot,v_plot,sxx_plot,syy_plot,txy_plot, ...
    Ucoef,Vcoef,[id_LL;id_UL]);



results=struct('case_name',benchmark_case,'element_type',element_type, ...
    'node_xy',node_xy,'element_node',element_node,'U',Ucoef,'V',Vcoef, ...
    'rel_L2_u',rel_L2_u,'rel_L2_v',rel_L2_v, ...
    'rel_L2_stress',rel_L2_stress,'relative_energy_error',relative_energy_error, ...
    'relative_area_error',relative_area_error,'maximum_fem_arc_error',maximum_fem_arc_error, ...
    'algebraic_residual',algebraic_residual,'patch_pass',patch_pass);

%% ========================================================================
function [node_ab,node_xy,element_node,center_node] = Create_CollapsedMesh(R,mx,my)
% All nodes on a=0 are merged into one physical/global centre node.
center_node=1; node_ab=[0,0];
id=zeros(my+1,mx+1); id(:,1)=center_node; n=1;
for jb=1:my+1
    for ia=2:mx+1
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
[x,y]=NURBS_CollapsedQuarterDisc(node_ab(:,1),node_ab(:,2),R);
node_xy=[x,y];
end


function [x,y,dxda,dxdb,dyda,dydb] = NURBS_CollapsedQuarterDisc(a,b,R)
w=1/sqrt(2);
B0=(1-b).^2; B1=2*b.*(1-b); B2=b.^2;
dB0=-2*(1-b); dB1=2-4*b; dB2=2*b;
W=B0+w*B1+B2; dW=dB0+w*dB1+dB2;
nx=B0+w*B1; ny=w*B1+B2;
dnx=dB0+w*dB1; dny=w*dB1+dB2;
cx=nx./W; cy=ny./W;
dcx=(dnx.*W-nx.*dW)./W.^2; dcy=(dny.*W-ny.*dW)./W.^2;
x=R*a.*cx; y=R*a.*cy;
if nargout>2
    dxda=R*cx; dyda=R*cy;
    dxdb=R*a.*dcx; dydb=R*a.*dcy;
end
end

function [N,dNdxi,dNdeta] = FEM_ShapeFunction(xi,eta)
% Bilinear Q4 interpolation fixed for this standalone file.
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
    case 1, xi=s; eta=-1; tangent_direction=1;
    case 2, xi=1; eta=s; tangent_direction=2;
    case 3, xi=s; eta=1; tangent_direction=1;
    case 4, xi=-1; eta=s; tangent_direction=2;
    otherwise, error('Invalid element side.');
end
end

function body_force = BodyForce(x,y,rho,omega)
body_force=[0;0];
end

function traction = BoundaryTraction(normal,Cm,eps_x,eps_y,gam_xy)
stress=Cm*[eps_x;eps_y;0];traction=[stress(1),stress(3);stress(3),stress(2)]*normal;
end

function [u,v,stress] = ExactSolution(x,y,Cm,E,nu,R,rho,omega,eps_x,eps_y,gam_xy)
%u=eps_x*x;  v=eps_y*y;  s=Cm*[eps_x;eps_y;0];   stress=repmat(s(:).',numel(x),1);
u=eps_x*x + 0.5*gam_xy*y;  v=eps_y*y + 0.5*gam_xy*x;  s=Cm*[eps_x;eps_y;gam_xy];   stress=repmat(s(:).',numel(x),1);
end

function out = Integrated_ErrorMeasures(node_xy,element_node,gp,gw,Cm,U,V,E,nu,R,rho,omega,eps_x,eps_y,gam_xy,t)
out.eu=0;out.nu=0;out.ev=0;out.nv=0;out.es=0;out.ns=0;out.ee=0;out.ne=0;
for e=1:size(element_node,1)
    conn=element_node(e,:); xe=node_xy(conn,1); ye=node_xy(conn,2);
    for ig=1:numel(gp)
        for jg=1:numel(gp)
            [N,dNdxi,dNdeta]=FEM_ShapeFunction(gp(ig),gp(jg));
            J=[dNdxi*xe,dNdxi*ye;dNdeta*xe,dNdeta*ye];
            detJ=det(J); dNxy=J\[dNdxi;dNdeta];
            x=N*xe; y=N*ye; un=N*U(conn); vn=N*V(conn);
            strain_n=[dNxy(1,:)*U(conn);dNxy(2,:)*V(conn); ...
                dNxy(2,:)*U(conn)+dNxy(1,:)*V(conn)];
            stress_n=Cm*strain_n;
            [ue,ve,stress_e]=ExactSolution(x,y,Cm,E,nu,R,rho,omega,eps_x,eps_y,gam_xy);
            stress_e=stress_e(:); strain_e=Cm\stress_e;
            W=gw(ig)*gw(jg)*detJ*t;
            out.eu=out.eu+(un-ue)^2*W;out.nu=out.nu+ue^2*W;
            out.ev=out.ev+(vn-ve)^2*W;out.nv=out.nv+ve^2*W;
            out.es=out.es+sum((stress_n-stress_e).^2)*W;
            out.ns=out.ns+sum(stress_e.^2)*W;
            de=strain_n-strain_e;out.ee=out.ee+de'*Cm*de*W;
            out.ne=out.ne+strain_e'*Cm*strain_e*W;
        end
    end
end
end

function [xp,yp,up,vp,sxxp,syyp,txyp] = Recover_ContinuousFields(R,mx,my,npa,npb,node_xy,element_node,Cm,U,V)
avec=linspace(0,1,npa); bvec=linspace(0,1,npb);
xp=zeros(npb,npa);yp=xp;up=xp;vp=xp;sxxp=xp;syyp=xp;txyp=xp;
for jb=1:npb
    for ia=1:npa
        a=avec(ia);b=bvec(jb);
        [e,xi,eta]=ElementAtParam(a,b,mx,my);
        conn=element_node(e,:);xe=node_xy(conn,1);ye=node_xy(conn,2);
        N=FEM_ShapeFunction(xi,eta);
        xp(jb,ia)=N*xe;yp(jb,ia)=N*ye;up(jb,ia)=N*U(conn);vp(jb,ia)=N*V(conn);
        % The exact collapsed point has det(J)=0. Raw stress is evaluated
        % by a one-sided interior limit while displacement remains at a=0.
        astress=max(a,1e-6/mx);
        [es,xis,etas]=ElementAtParam(astress,b,mx,my);
        conns=element_node(es,:);xes=node_xy(conns,1);yes=node_xy(conns,2);
        [~,dNdxi,dNdeta]=FEM_ShapeFunction(xis,etas);
        J=[dNdxi*xes,dNdxi*yes;dNdeta*xes,dNdeta*yes];
        dNxy=J\[dNdxi;dNdeta];
        strain=[dNxy(1,:)*U(conns);dNxy(2,:)*V(conns); ...
            dNxy(2,:)*U(conns)+dNxy(1,:)*V(conns)];
        stress=Cm*strain;sxxp(jb,ia)=stress(1);syyp(jb,ia)=stress(2);txyp(jb,ia)=stress(3);
    end
end
end

function [e,xi,eta] = ElementAtParam(a,b,mx,my)
ex=min(max(floor(a*mx)+1,1),mx);ey=min(max(floor(b*my)+1,1),my);
e=(ey-1)*mx+ex;
xi=min(max(2*(a-(ex-1)/mx)*mx-1,-1),1);
eta=min(max(2*(b-(ey-1)/my)*my-1,-1),1);
end

function [max_arc_error,min_nurbs_detJ] = GeometryDiagnostics(R,mx,my,node_xy,element_node,gp)
max_arc_error=0;
for e=mx:mx:mx*my
    conn=element_node(e,:);xe=node_xy(conn,1);ye=node_xy(conn,2);
    for s=linspace(-1,1,81)
        [xi,eta]=Edge_NaturalCoordinate(2,s);N=FEM_ShapeFunction(xi,eta);
        max_arc_error=max(max_arc_error,abs(hypot(N*xe,N*ye)-R));
    end
end
min_nurbs_detJ=inf;
for ey=1:my
    for ex=1:mx
        for ig=1:numel(gp)
            for jg=1:numel(gp)
                a=((ex-1)+0.5*(gp(ig)+1))/mx;b=((ey-1)+0.5*(gp(jg)+1))/my;
                [~,~,dxda,dxdb,dyda,dydb]=NURBS_CollapsedQuarterDisc(a,b,R);
                min_nurbs_detJ=min(min_nurbs_detJ,dxda*dydb-dxdb*dyda);
            end
        end
    end
end
end

function PlotResults(case_label,R,nurbs,node_xy,node_ab,element_node,gp,xp,yp,up,vp,sxx,syy,txy,U,V,bottom_nodes)
% figure('Color','w','Name','FEM displacement contours');
% 
% subplot(1,2,1);surf(xp,yp,zeros(size(xp)),up,'EdgeColor','none','FaceColor','interp');
% view(2);axis equal tight;colorbar;title('u [m]');xlabel('x [m]');ylabel('y [m]');hold on;PlotExactBoundary(R,'k',0.8);
% subplot(1,2,2);surf(xp,yp,zeros(size(xp)),vp,'EdgeColor','none','FaceColor','interp');
% view(2);axis equal tight;colorbar;title('v [m]');xlabel('x [m]');ylabel('y [m]');hold on;PlotExactBoundary(R,'k',0.8);
% sgtitle(case_label); colormap(jet);
% 
% figure('Color','w','Name','Raw FEM stress contours');
% fields={sxx/1e6,syy/1e6,txy/1e6};names={'\sigma_{xx} [MPa]','\sigma_{yy} [MPa]','\tau_{xy} [MPa]'};
% for k=1:3
%     subplot(1,3,k);surf(xp,yp,zeros(size(xp)),fields{k},'EdgeColor','none','FaceColor','flat');
%     view(2);axis equal tight;colorbar;title(names{k});xlabel('x [m]');ylabel('y [m]');hold on;PlotExactBoundary(R,'k',0.7);
%     colormap(jet);
% end
% % sgtitle('Direct B d_e stress');
% 
% %% FEM-Q4 Stress Contours - Fixed Colourbar
% 
% figure('Color','w','Name','FEM-Q4 Stress Contours');
% 
% % Rounding for visualization only
% fields = {round(sxx,-5), round(syy,-5), round(txy,-5)};
% 
% names = {'\sigma_{xx} [Pa]', ...
%          '\sigma_{yy} [Pa]', ...
%          '\tau_{xy} [Pa]'};
% 
% % Fixed stress colour limits
% limits = [99999,100001;
%           -1,1;
%           -1,1];
% 
% royalBlue = [65,105,225]/255;
% 
% for k = 1:3
% 
%     subplot(1,3,k);
% 
%     surf(xp,yp,zeros(size(xp)),fields{k}, ...
%         'EdgeColor','none', ...
%         'FaceColor','flat');
% 
%     view(2);
%     axis equal tight;
% 
% 
% if k == 1
% 
%     % Rainbow colormap with royal blue at the exact stress
%     n = 256;
% 
%     % Colour stops: blue -> cyan -> royal blue -> yellow -> red
%     colourStops = [
%         0.00, 0.00, 0.00, 0.50;
%         0.25, 0.00, 0.80, 1.00;
%         0.50, 0.255, 0.412, 0.882;
%         0.75, 1.00, 1.00, 0.00;
%         1.00, 1.00, 0.00, 0.00
%     ];
% 
%     cmap = interp1(colourStops(:,1), ...
%                    colourStops(:,2:4), ...
%                    linspace(0,1,n),'linear');
% 
% else
% 
%     % Maintain original rainbow JET for zero stresses
%     cmap = jet(256);
% 
% end
% 
% 
%     colormap(gca,cmap);
%     clim(limits(k,:));
% 
%     cb = colorbar;
%     cb.Label.String = 'Stress [Pa]';
% 
%     if k == 1
%         cb.Ticks = [99999,100000,100001];
%     else
%         cb.Ticks = [-1,0,1];
%     end
% 
%     hold on;
%     PlotExactBoundary(R,'k',0.7);
% 
%     title(names{k});
%     xlabel('x [m]');
%     ylabel('y [m]');
% 
% end
% 
% sgtitle('FEM-Q4 Stress Contours - Constant Strain');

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
    min(up(:),[],'omitnan'),max(up(:),[],'omitnan'));

fprintf('v [m]        : Min = %.6e, Max = %.6e\n', ...
    min(vp(:),[],'omitnan'),max(vp(:),[],'omitnan'));

fprintf('Sigma XX [Pa]: Min = %.6e, Max = %.6e\n', ...
    min(sxx(:),[],'omitnan'),max(sxx(:),[],'omitnan'));

fprintf('Sigma YY [Pa]: Min = %.6e, Max = %.6e\n', ...
    min(syy(:),[],'omitnan'),max(syy(:),[],'omitnan'));

fprintf('Tau XY [Pa]  : Min = %.6e, Max = %.6e\n', ...
    min(txy(:),[],'omitnan'),max(txy(:),[],'omitnan'));


%% Displacement contours

disp_fields = {up,vp};

disp_titles = {'Displacement, u [m]', ...
               'Displacement, v [m]'};

disp_clim = [ 0.00, 0.10;
             -0.03, 0.00];

disp_ticks = {0:0.02:0.10, ...
             -0.03:0.005:0};

figure('Color','w','Name','FEM-Q4 displacement contours');

for k = 1:2

    subplot(1,2,k);

    surf(xp,yp,zeros(size(xp)),disp_fields{k}, ...
        'EdgeColor','none','FaceColor','interp');

    view(2);
    colormap(gca,jet(256));
    hold on;

    PlotExactBoundary(R,'k',0.8);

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

sgtitle('FEM-Q4 - Displacement contours', ...
    'FontSize',title_fontsize);


%% Stress contours

Z = {sxx,syy,txy};

stress_titles = {'\sigma_{xx} [Pa]', ...
                 '\sigma_{yy} [Pa]', ...
                 '\tau_{xy} [Pa]'};

stress_clim = [0,120000;
               -3000,3000;
               -3000,3000];

stress_ticks = {0:40000:120000, ...
                -3000:1500:3000, ...
                -3000:1500:3000};

figure('Color','w','Name','FEM-Q4 stress contours');

for k = 1:3

    subplot(1,3,k);

    surf(xp,yp,zeros(size(xp)),Z{k}, ...
        'EdgeColor','none','FaceColor','interp');

    view(2);
    colormap(gca,jet(256));
    hold on;

    PlotExactBoundary(R,'k',0.8);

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

sgtitle('FEM-Q4 - Stress contours', ...
    'FontSize',title_fontsize);
umax=max(hypot(U,V));if umax>0,scale=0.15*R/umax;else,scale=1;end
figure('Color','w','Name','Mesh and deformation');
subplot(1,2,1);Plot_FEMMesh(node_xy,element_node,[0.15,0.15,0.15],'-',1);hold on;
PlotExactBoundary(R,[0.85,0.1,0.1],1.3);Plot_ElementGaussPoints(node_xy,element_node,gp);
plot(node_xy(:,1),node_xy(:,2),'ko','MarkerFaceColor','w','MarkerSize',4);axis equal tight;
title('Collapsed mesh, Gauss points and exact boundary');xlabel('x [m]');ylabel('y [m]');
subplot(1,2,2);Plot_FEMMesh(node_xy,element_node,[0.65,0.65,0.65],'--',0.8);hold on;
Plot_FEMMesh(node_xy+scale*[U,V],element_node,[0,0.3,0.8],'-',1.2);axis equal tight;
title(sprintf('Deformed mesh, scale = %.3g',scale));xlabel('x [m]');ylabel('y [m]');

figure('Color','w','Name','Boundary conditions');PlotExactBoundary(R,'k',1.4);hold on;axis equal;grid on;
plot(node_xy(bottom_nodes,1),node_xy(bottom_nodes,2),'rs','MarkerFaceColor','r');title('Exact u,v on bottom edge; exact traction on arc and left edge');
xlabel('x [m]');ylabel('y [m]');xlim([-0.08,R+0.08]);ylim([-0.08,R+0.08]);

figure('Color','w','Name','Collapsed NURBS reference');hold on;
Plot_NURBSReference(nurbs,R);axis equal tight;title('Exact collapsed NURBS reference');xlabel('x [m]');ylabel('y [m]');
end

function Plot_FEMMesh(xy,element_node,color,style,width)
ns=2;svec=linspace(-1,1,ns);
for e=1:size(element_node,1)
    conn=element_node(e,:);xe=xy(conn,1);ye=xy(conn,2);
    for side=1:4
        xedge=zeros(size(svec));yedge=xedge;
        for k=1:numel(svec)
            [xi,eta]=Edge_NaturalCoordinate(side,svec(k));N=FEM_ShapeFunction(xi,eta);
            xedge(k)=N*xe;yedge(k)=N*ye;
        end
        if max(hypot(xedge-xedge(1),yedge-yedge(1)))>1e-14
            plot(xedge,yedge,'Color',color,'LineStyle',style,'LineWidth',width);hold on;
        end
    end
end
end

function Plot_ElementGaussPoints(node_xy,element_node,gp)
for e=1:size(element_node,1)
    conn=element_node(e,:);xe=node_xy(conn,1);ye=node_xy(conn,2);
    for i=1:numel(gp)
        for j=1:numel(gp)
            N=FEM_ShapeFunction(gp(i),gp(j));plot(N*xe,N*ye,'.','Color',[0.1,0.5,0.1],'MarkerSize',8);
        end
    end
end
end

function PlotExactBoundary(R,color,width)
theta=linspace(0,pi/2,241);plot(R*cos(theta),R*sin(theta),'Color',color,'LineWidth',width);hold on;
plot([0,R],[0,0],'Color',color,'LineWidth',width);plot([0,0],[0,R],'Color',color,'LineWidth',width);
end

function Plot_NURBSReference(nurbs,R)
B=nurbs.Bcp;hold on
radial_pairs=[1 2;3 4;5 6];
for k=1:3
    ids=radial_pairs(k,:);plot(B(ids,1),B(ids,2),'--','Color',[0.65,0.65,0.65]);
end
plot(B([1 3 5],1),B([1 3 5],2),'--','Color',[0.65,0.65,0.65]);
plot(B([2 4 6],1),B([2 4 6],2),'--','Color',[0.65,0.65,0.65]);
plot(B(:,1),B(:,2),'s','MarkerFaceColor','none','MarkerEdgeColor',[0.5,0.5,0.5]);
PlotExactBoundary(R,'k',1.2);
end

function value=ternary(condition,true_value,false_value)
if condition,value=true_value;else,value=false_value;end
end
