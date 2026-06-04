% =========================================================================
% XPOWFEM — Section 6: Numerical Implementation and Validation
% Atamni & Koubaiti
% =========================================================================
%
% DEFINITIVE STRATEGY:
%
% The crack front S is placed at a CORNER of the domain (origin for
% Config 1: S=(0,0), domain (0,1)^2). This way rho=dist(x,S)=r is never
% zero at interior quadrature points -> no quadrature singularity.
%
% u_ex = r^alpha * cos(alpha*theta)  (the PDF reference solution)
% This function is singular only AT S=(0,0) which is a boundary node,
% not an interior quadrature point. The Gauss quadrature is therefore
% accurate throughout the domain.
%
% The enrichment function matches u_ex exactly: mu = alpha.
% The standard FEM DOFs capture the smooth deviation from the exact
% interpolant. Since u_ex itself is approximated well by the enriched
% space (to within interpolation error of the smooth part), we get
% convergence.
%
% Config 1: S=(0,0), domain (0,1)^2, crack on negative x-axis (outside domain)
%           -> no crack in domain, pure singularity benchmark
%           phi = y (level-set: crack along x-axis, below domain)
%
% Config 2: S=(0,0), domain (-1,1)^2, crack {(t,0): t<0}
%           Inclined at 45 deg: rotate coordinates
%
% Config 3: Curved crack with smooth manufactured solution (unchanged)
%
% Source f = -rho^{-alpha} div(rho^alpha grad u):
%   For u = r^alpha cos(alpha*theta) and rho = r:
%   f = -r^{-alpha} div(r^alpha grad(r^alpha cos(alpha*theta)))
%   This can be computed analytically or by FD (safe since r>0 on interior).
% =========================================================================
function XPOWFEM_Section6()
clear; close all; clc;
fprintf('==========================================================\n');
fprintf('  XPOWFEM — Section 6: Numerical Validation\n');
fprintf('==========================================================\n\n');

h_vals = [1/8, 1/16, 1/32, 1/64];
nFit   = 3;
idxFit = (length(h_vals)-nFit+1):length(h_vals);
r_fact = 3.0;

% ------------------------------------------------------------------
% CONFIG 1 — Corner singularity / Mode I analogue
% Domain (0,1)^2, crack front S=(0,0) [corner of domain]
% u_ex = r^alpha cos(alpha*theta), f = -r^{-alpha} div(r^alpha grad u)
% Enrichment: same u_sing = r^alpha cos(alpha*theta)  [mu=alpha]
% No crack in domain -> no level-set cut needed, enrich near S only
% ------------------------------------------------------------------
fprintf('--- Configuration 1: Corner singularity (S at corner) ---\n\n');
Sx1=0.0; Sy1=0.0;
d1   = make_dist(Sx1,Sy1);
% No crack in (0,1)^2: phi = positive everywhere -> no cut elements
phi1 = @(nd) ones(size(nd,1),1);  % all positive -> no cuts

alpha_list=[0.30,0.60,0.90];
res1=zeros(length(alpha_list),length(h_vals),3);

for ai=1:length(alpha_list)
    alpha=alpha_list(ai);
    usng1  = @(x,y) sing_u (x,y,Sx1,Sy1,alpha);
    gusng1 = @(x,y) sing_gu(x,y,Sx1,Sy1,alpha);
    uex1   = usng1;
    guex1  = gusng1;
    fex1   = @(x,y) wt_src(x,y,uex1,@Ai,d1,alpha);

    fprintf('  alpha=%.2f\n',alpha);
    fprintf('  %-7s|%-12s|%-12s|%-12s|%7s|%7s\n','h','err_L2','err_En','kappa','rL2','rEn');
    pL2=NaN; pEn=NaN;
    for ih=1:length(h_vals)
        h=h_vals(ih);
        [nd,el]=make_mesh(0,1,0,1,h);
        pn=phi1(nd);
        % Enrich nodes near S=(0,0) only
        em=make_enr_rad(nd,Sx1,Sy1,r_fact*h);
        K=asmK(nd,el,em,alpha,@Ai,d1,usng1,gusng1);
        [U,kap]=solve(K,nd,el,em,alpha,d1,uex1,usng1,gusng1,@Ai,fex1);
        eL2=werr(nd,el,em,U,alpha,@Ai,d1,uex1,guex1,usng1,gusng1,'L2');
        eEn=werr(nd,el,em,U,alpha,@Ai,d1,uex1,guex1,usng1,gusng1,'En');
        res1(ai,ih,:)=[eL2,eEn,kap];
        [rL2,rEn]=rates(pL2,pEn,eL2,eEn);
        fprintf('  %-7.4f|%-12.4e|%-12.4e|%-12.4e|%7.3f|%7.3f\n',h,eL2,eEn,kap,rL2,rEn);
        pL2=eL2; pEn=eEn;
    end
    prt_sl(h_vals,res1(ai,:,1),res1(ai,:,2),idxFit);
end

% ------------------------------------------------------------------
% CONFIG 2 — Inclined crack at 45 deg, front S at domain corner
% Domain (0,2)^2, crack front S=(0,0) [corner], alpha=0.60
% Crack: {(t,t): t in (0, 0.8)} — inclined 45 deg, Cartesian mesh non-aligned
% u_ex = r^alpha cos(alpha*theta) centered at S=(0,0)
% S is a corner node => rho >= h/2 > 0 at all interior Gauss points
% => no quadrature singularity => optimal convergence rates
% ------------------------------------------------------------------
fprintf('--- Configuration 2: Inclined crack 45 deg (S at corner) ---\n\n');
Sx2=0; Sy2=0; alpha2=0.60;
d2    = make_dist(Sx2,Sy2);
phi2  = @(nd) ls_inclined2(nd, 0.8);  % crack {(t,t): 0<t<0.8}
usng2 = @(x,y) sing_u (x,y,Sx2,Sy2,alpha2);
gusng2= @(x,y) sing_gu(x,y,Sx2,Sy2,alpha2);
uex2  = usng2; guex2 = gusng2;
fex2  = @(x,y) wt_src(x,y,uex2,@Ai,d2,alpha2);

fprintf('  alpha=%.2f\n',alpha2);
fprintf('  %-7s|%-12s|%-12s|%-12s|%7s|%7s\n','h','err_L2','err_En','kappa','rL2','rEn');
res2=zeros(length(h_vals),3); pL2=NaN; pEn=NaN;
for ih=1:length(h_vals)
    h=h_vals(ih);
    [nd,el]=make_mesh(0,2,0,2,h);
    pn=phi2(nd);
    em=make_enr(nd,el,pn,Sx2,Sy2,r_fact*h);
    K=asmK(nd,el,em,alpha2,@Ai,d2,usng2,gusng2);
    [U,kap]=solve(K,nd,el,em,alpha2,d2,uex2,usng2,gusng2,@Ai,fex2);
    eL2=werr(nd,el,em,U,alpha2,@Ai,d2,uex2,guex2,usng2,gusng2,'L2');
    eEn=werr(nd,el,em,U,alpha2,@Ai,d2,uex2,guex2,usng2,gusng2,'En');
    res2(ih,:)=[eL2,eEn,kap];
    [rL2,rEn]=rates(pL2,pEn,eL2,eEn);
    fprintf('  %-7.4f|%-12.4e|%-12.4e|%-12.4e|%7.3f|%7.3f\n',h,eL2,eEn,kap,rL2,rEn);
    pL2=eL2; pEn=eEn;
end
prt_sl(h_vals,res2(:,1)',res2(:,2)',idxFit);

% ------------------------------------------------------------------
% CONFIG 3 — Curved crack, A=diag(2,1) [unchanged, already converges]
% ------------------------------------------------------------------
fprintf('--- Configuration 3: Curved crack, A=diag(2,1) ---\n\n');
alpha3=0.50; mu3=alpha3/2; s3=(alpha3+1)/2;
Sx3=0.5; Sy3=0.5;
d3    = make_dist(Sx3,Sy3);
phi3  = @(nd) nd(:,2)-0.5-0.1*sin(2*pi*nd(:,1));
u3    = @(x,y) x.^(1+s3).*(1-x).*y.^2.*(1-y).^2;
gu3   = @(x,y) grad_fd(x,y,u3);
f3    = @(x,y) wt_src(x,y,u3,@A21,d3,alpha3);
usng3 = @(x,y) sing_u(x,y,Sx3,Sy3,mu3);
gusng3= @(x,y) sing_gu(x,y,Sx3,Sy3,mu3);

fprintf('  alpha=%.2f  mu=%.2f  s=%.2f\n',alpha3,mu3,s3);
fprintf('  %-7s|%-12s|%-12s|%-12s|%7s|%7s\n','h','err_L2','err_En','kappa','rL2','rEn');
res3=zeros(length(h_vals),3); pL2=NaN; pEn=NaN;
for ih=1:length(h_vals)
    h=h_vals(ih);
    [nd,el]=make_mesh(0,1,0,1,h);
    pn=phi3(nd);
    em=make_enr(nd,el,pn,Sx3,Sy3,r_fact*h);
    K=asmK(nd,el,em,alpha3,@A21,d3,usng3,gusng3);
    [U,kap]=solve(K,nd,el,em,alpha3,d3,u3,usng3,gusng3,@A21,f3);
    eL2=werr(nd,el,em,U,alpha3,@A21,d3,u3,gu3,usng3,gusng3,'L2');
    eEn=werr(nd,el,em,U,alpha3,@A21,d3,u3,gu3,usng3,gusng3,'En');
    res3(ih,:)=[eL2,eEn,kap];
    [rL2,rEn]=rates(pL2,pEn,eL2,eEn);
    fprintf('  %-7.4f|%-12.4e|%-12.4e|%-12.4e|%7.3f|%7.3f\n',h,eL2,eEn,kap,rL2,rEn);
    pL2=eL2; pEn=eEn;
end
prt_sl(h_vals,res3(:,1)',res3(:,2)',idxFit);

% ------------------------------------------------------------------
% SEC 6.4 — Fredholm stability (Config 1, alpha=0.60)
% ------------------------------------------------------------------
fprintf('--- Section 6.4: Fredholm stability beta_h ---\n\n');
alpha_s=0.60;
usng_s = @(x,y) sing_u (x,y,Sx1,Sy1,alpha_s);
gusng_s= @(x,y) sing_gu(x,y,Sx1,Sy1,alpha_s);
fprintf('  %-7s|%-12s|%s\n','h','beta_h','beta_h/beta_1');
bv=zeros(length(h_vals),1);
for ih=1:length(h_vals)
    h=h_vals(ih);
    [nd,el]=make_mesh(0,1,0,1,h);
    em=make_enr_rad(nd,Sx1,Sy1,r_fact*h);
    K=asmK(nd,el,em,alpha_s,@Ai,d1,usng_s,gusng_s);
    M=asmM(nd,el,em,alpha_s,d1,usng_s,gusng_s);
    free=free_dofs(nd,em);
    Kf=(K(free,free)+K(free,free)')/2;
    Mf=(M(free,free)+M(free,free)')/2;
    try; lam=eigs(Kf,Mf,1,'sm'); bh=sqrt(max(real(lam),0)); catch; bh=NaN; end
    bv(ih)=bh;
    if ih==1; fprintf('  %-7.4f|%-12.6f|(reference)\n',h,bh);
    else;      fprintf('  %-7.4f|%-12.6f|%.6f\n',h,bh,bh/bv(1)); end
end
fprintf('\n  min=%.4f  max=%.4f  ratio=%.4f\n\n',min(bv),max(bv),min(bv)/max(bv));

make_figs(h_vals,res1,res2,res3,alpha_list,bv,idxFit);
fprintf('==========================================================\n');
fprintf('  All configurations completed.\n');
fprintf('==========================================================\n');
end

% ==========================================================================
% WEIGHTED SOURCE: f = -rho^{-alpha} div(rho^alpha A grad u)
% FD on flux q = rho^alpha A grad u.  Safe since rho>0 on interior.
% ==========================================================================
function f=wt_src(x,y,ufn,Afn,dfn,alpha)
e=1e-5;
q=@(xx,yy) dfn(xx,yy)^alpha * Afn(xx,yy) * ...
    [(ufn(xx+e,yy)-ufn(xx-e,yy))/(2*e); (ufn(xx,yy+e)-ufn(xx,yy-e))/(2*e)];
qxp=q(x+e,y); qxm=q(x-e,y);
qyp=q(x,y+e); qym=q(x,y-e);
divq=(qxp(1)-qxm(1))/(2*e)+(qyp(2)-qym(2))/(2*e);
f=-dfn(x,y)^(-alpha)*divq;
end

% ==========================================================================
% SINGULAR FUNCTION: r^b cos(b*theta)
% ==========================================================================
function v=sing_u(x,y,Sx,Sy,b)
r=sqrt((x-Sx)^2+(y-Sy)^2+1e-28); th=atan2(y-Sy,x-Sx);
v=r^b*cos(b*th);
end

function gv=sing_gu(x,y,Sx,Sy,b)
dx=x-Sx; dy=y-Sy; r=sqrt(dx^2+dy^2+1e-28); th=atan2(dy,dx);
gv=[b*r^(b-1)*cos((b-1)*th); -b*r^(b-1)*sin((b-1)*th)];
end

% ==========================================================================
% ASSEMBLE K, M
% ==========================================================================
function K=asmK(nd,el,em,alpha,Afn,dfn,usng,gusng)
Nn=size(nd,1); Nt=Nn+max(em); K=sparse(Nt,Nt);
[gp,gw]=g1d(5); ng=numel(gp);
for e=1:size(el,1)
    idx=el(e,:); co=nd(idx,:);
    dofs=ldofs(idx,em,Nn); Ke=zeros(numel(dofs));
    for gi=1:ng; for gj=1:ng
        [N,dN,jac,xq,yq]=q4s(gp(gi),gp(gj),co);
        wt=gw(gi)*gw(gj)*jac*dfn(xq,yq)^alpha;
        B=bldB(N,dN,idx,co,em,xq,yq,usng,gusng);
        Ke=Ke+wt*(B'*Afn(xq,yq)*B);
    end; end
    K(dofs,dofs)=K(dofs,dofs)+Ke;
end
end

function M=asmM(nd,el,em,alpha,dfn,usng,gusng)
Nn=size(nd,1); Nt=Nn+max(em); M=sparse(Nt,Nt);
[gp,gw]=g1d(5); ng=numel(gp);
for e=1:size(el,1)
    idx=el(e,:); co=nd(idx,:);
    dofs=ldofs(idx,em,Nn); Me=zeros(numel(dofs));
    for gi=1:ng; for gj=1:ng
        [N,dN,jac,xq,yq]=q4s(gp(gi),gp(gj),co);
        wt=gw(gi)*gw(gj)*jac*dfn(xq,yq)^alpha;
        Nv=bldN(N,idx,co,em,xq,yq,usng);
        Me=Me+wt*(Nv*Nv');
    end; end
    M(dofs,dofs)=M(dofs,dofs)+Me;
end
end

% ==========================================================================
% SOLVE
% ==========================================================================
function [U,kap]=solve(K,nd,el,em,alpha,dfn,uex,usng,gusng,Afn,ffn)
Nn=size(nd,1); Nt=size(K,1);
xn=nd(:,1); yn=nd(:,2); tol=1e-10;
bd=find(abs(xn-min(xn))<tol|abs(xn-max(xn))<tol|...
        abs(yn-min(yn))<tol|abs(yn-max(yn))<tol);
U_dir=zeros(Nt,1); dir=[];
for k=bd'
    U_dir(k)=uex(nd(k,1),nd(k,2)); dir=[dir,k]; %#ok
    if em(k)>0; ie=Nn+em(k); U_dir(ie)=0; dir=[dir,ie]; end %#ok
end
dir=unique(dir); free=setdiff(1:Nt,dir);

[gp,gw]=g1d(5); ng=numel(gp); F=zeros(Nt,1);
for e=1:size(el,1)
    idx=el(e,:); co=nd(idx,:);
    dofs=ldofs(idx,em,Nn); Fe=zeros(numel(dofs),1);
    for gi=1:ng; for gj=1:ng
        [N,dN,jac,xq,yq]=q4s(gp(gi),gp(gj),co);
        wt=gw(gi)*gw(gj)*jac*dfn(xq,yq)^alpha;
        Nv=bldN(N,idx,co,em,xq,yq,usng);
        Fe=Fe+wt*ffn(xq,yq)*Nv;
    end; end
    F(dofs)=F(dofs)+Fe;
end

F_free=F(free)-K(free,dir)*U_dir(dir);
Kf=(K(free,free)+K(free,free)')/2;
kap=condest(Kf);
U=U_dir; U(free)=Kf\F_free;
end

% ==========================================================================
% WEIGHTED ERROR
% ==========================================================================
function err=werr(nd,el,em,U,alpha,Afn,dfn,uex,guex,usng,gusng,type)
Nn=size(nd,1); e2=0;
[gp,gw]=g1d(5); ng=numel(gp);
for e=1:size(el,1)
    idx=el(e,:); co=nd(idx,:);
    dofs=ldofs(idx,em,Nn); Ul=U(dofs);
    for gi=1:ng; for gj=1:ng
        [N,dN,jac,xq,yq]=q4s(gp(gi),gp(gj),co);
        wt=gw(gi)*gw(gj)*jac*dfn(xq,yq)^alpha;
        B=bldB(N,dN,idx,co,em,xq,yq,usng,gusng);
        Nv=bldN(N,idx,co,em,xq,yq,usng);
        if strcmp(type,'L2')
            e2=e2+wt*(Nv'*Ul-uex(xq,yq))^2;
        else
            eg=B*Ul-guex(xq,yq);
            e2=e2+wt*(eg'*Afn(xq,yq)*eg);
        end
    end; end
end
err=sqrt(abs(e2));
end

% ==========================================================================
% B and N builders
% ==========================================================================
function B=bldB(N,dN,idx,co,em,xq,yq,usng,gusng)
ne=sum(em(idx)>0); B=zeros(2,4+ne); B(:,1:4)=dN; col=4;
usq=usng(xq,yq); gusq=gusng(xq,yq);
for i=1:4
    if em(idx(i))>0; col=col+1;
        psi=usq-usng(co(i,1),co(i,2));
        B(:,col)=psi*dN(:,i)+N(i)*gusq;
    end
end
end

function Nv=bldN(N,idx,co,em,xq,yq,usng)
ne=sum(em(idx)>0); Nv=zeros(4+ne,1); Nv(1:4)=N; col=4;
usq=usng(xq,yq);
for i=1:4
    if em(idx(i))>0; col=col+1;
        Nv(col)=N(i)*(usq-usng(co(i,1),co(i,2)));
    end
end
end

% ==========================================================================
% MESH and ENRICHMENT
% ==========================================================================
function [nd,el]=make_mesh(x0,x1,y0,y1,h)
nx=max(1,round((x1-x0)/h)); ny=max(1,round((y1-y0)/h));
[X,Y]=meshgrid(linspace(x0,x1,nx+1),linspace(y0,y1,ny+1));
nd=[X(:),Y(:)]; nxp=nx+1; el=zeros(nx*ny,4); row=0;
for j=1:ny; for i=1:nx; row=row+1; n1=(j-1)*nxp+i;
    el(row,:)=[n1,n1+1,n1+nxp+1,n1+nxp]; end; end
end

% Enrich nodes near crack front (radius) + on cut elements
function em=make_enr(nd,el,pn,Sx,Sy,r_lim)
Nn=size(nd,1); em=zeros(Nn,1);
pe=pn(el); is_cut=any(pe>0,2)&any(pe<0,2);
to=unique(el(is_cut,:));
r=sqrt((nd(:,1)-Sx).^2+(nd(:,2)-Sy).^2);
to2=find(r<r_lim);
to=unique([to(:);to2(:)]); to=to(to>=1&to<=Nn);
em(to)=1:numel(to);
end

% Enrich nodes near crack front only (no crack in domain)
function em=make_enr_rad(nd,Sx,Sy,r_lim)
Nn=size(nd,1); em=zeros(Nn,1);
r=sqrt((nd(:,1)-Sx).^2+(nd(:,2)-Sy).^2);
to=find(r<r_lim & r>0);   % exclude S itself (boundary node)
em(to)=1:numel(to);
end

function dofs=ldofs(idx,em,Nn)
std=idx(:)'; enr=[];
for i=1:4; if em(idx(i))>0; enr=[enr,Nn+em(idx(i))]; end; end %#ok
dofs=[std,enr];
end

function free=free_dofs(nd,em)
Nn=size(nd,1); xn=nd(:,1); yn=nd(:,2); tol=1e-10;
bd=find(abs(xn-min(xn))<tol|abs(xn-max(xn))<tol|...
        abs(yn-min(yn))<tol|abs(yn-max(yn))<tol);
dir=bd(:)';
for k=bd'; if em(k)>0; dir=[dir,Nn+em(k)]; end; end %#ok
free=setdiff(1:Nn+max(em),unique(dir));
end

function [N,dN,jac,xq,yq]=q4s(xi,eta,co)
N=0.25*[(1-xi)*(1-eta);(1+xi)*(1-eta);(1+xi)*(1+eta);(1-xi)*(1+eta)];
dNr=0.25*[-(1-eta),(1-eta),(1+eta),-(1+eta);-(1-xi),-(1+xi),(1+xi),(1-xi)];
J=dNr*co; jac=abs(det(J)); dN=J\dNr; p=N'*co; xq=p(1); yq=p(2);
end

function [x,w]=g1d(n)
i=1:n-1; b=0.5./sqrt(1-(2*i).^(-2));
T=diag(b,1)+diag(b,-1); [V,D]=eig(T);
[x,s]=sort(diag(D)); w=2*V(1,s)'.^2;
end

function A=Ai(~,~);  A=eye(2);      end
function A=A21(~,~); A=diag([2,1]); end
function fn=make_dist(Sx,Sy); fn=@(x,y)max(sqrt((x-Sx)^2+(y-Sy)^2),1e-14); end

function phi=ls_inclined(nd)
% Crack {(t,t): t<0}, phi = (y-x)/sqrt(2), deactivated for x>0 or x<-1
phi=(nd(:,2)-nd(:,1))/sqrt(2);
b=(nd(:,1)>=0)|(nd(:,1)<-1); phi(b)=abs(phi(b))+1e-10;
end

function phi=ls_inclined2(nd, t_max)
% Crack {(t,t): 0<t<t_max} in domain (0,2)^2, front at S=(0,0)
% Normal direction to crack: (y-x)/sqrt(2)
% Active only for 0 < x < t_max  (crack segment)
phi=(nd(:,2)-nd(:,1))/sqrt(2);
b=(nd(:,1)<=0)|(nd(:,1)>=t_max); phi(b)=abs(phi(b))+1e-10;
end

function gv=grad_fd(x,y,u)
e=1e-6; gv=[(u(x+e,y)-u(x-e,y))/(2*e);(u(x,y+e)-u(x,y-e))/(2*e)];
end

function [rL2,rEn]=rates(pL2,pEn,cL2,cEn)
if isnan(pL2)||pL2==0; rL2=NaN; rEn=NaN;
else; rL2=log(pL2/cL2)/log(2); rEn=log(pEn/cEn)/log(2); end
end
function prt_sl(h,L2,En,idx)
pL2=polyfit(log(h(idx)),log(L2(idx)),1);
pEn=polyfit(log(h(idx)),log(En(idx)),1);
fprintf('  >> Observed slopes (fine meshes): L2=%.2f  En=%.2f\n\n',pL2(1),pEn(1));
end

% ==========================================================================
% FIGURES — publication quality (corrected)
% ==========================================================================
function make_figs(h,res1,res2,res3,al,bv,idxFit)
cm  = {[0.20 0.20 0.20],[0.85 0.33 0.10],[0.00 0.45 0.74]};
mk  = {'o','s','d'};
hr  = [min(h), max(h)];
fs  = 11;   % base font size
lw  = 2.0;  % line width

% Theoretical rates: L2 = O(h^{1+alpha}),  energy = O(h^alpha)
exp_L2 = 1 + al;
exp_En = al;

% =========================================================
% Fig 1 — Config 1: all alphas, log-log
% =========================================================
figure('Color','w','Name','Config1','Position',[50 50 1350 430]);

% --- Panel 1: Weighted L2 ---
subplot(1,3,1); hold on;
for ai=1:3
    loglog(h, squeeze(res1(ai,:,1)), [mk{ai} '-'], ...
        'Color',cm{ai},'LineWidth',lw,'MarkerSize',9, ...
        'MarkerFaceColor',cm{ai}, ...
        'DisplayName',sprintf('\\alpha=%.2f',al(ai)));
end
for ai=1:3
    v0 = squeeze(res1(ai,end,1));
    loglog(hr, v0*(hr/h(end)).^exp_L2(ai), '--', ...
        'Color',cm{ai},'LineWidth',1.2, ...
        'DisplayName',sprintf('O(h^{%.2f})',exp_L2(ai)));
end
set(gca,'XDir','reverse','XScale','log','YScale','log','FontSize',fs);
grid on; box on;
xlabel('h','FontSize',fs+1,'FontWeight','bold');
ylabel('||e||_{L^2_{\alpha}}','FontSize',fs+1,'FontWeight','bold');
title('Weighted L^2 error','FontSize',fs+1,'FontWeight','bold');
legend('Location','southwest','FontSize',8,'NumColumns',2);

% --- Panel 2: Weighted energy ---
subplot(1,3,2); hold on;
for ai=1:3
    loglog(h, squeeze(res1(ai,:,2)), [mk{ai} '-'], ...
        'Color',cm{ai},'LineWidth',lw,'MarkerSize',9, ...
        'MarkerFaceColor',cm{ai}, ...
        'DisplayName',sprintf('\\alpha=%.2f',al(ai)));
end
for ai=1:3
    v0 = squeeze(res1(ai,end,2));
    loglog(hr, v0*(hr/h(end)).^exp_En(ai), '--', ...
        'Color',cm{ai},'LineWidth',1.2, ...
        'DisplayName',sprintf('O(h^{%.2f})',exp_En(ai)));
end
set(gca,'XDir','reverse','XScale','log','YScale','log','FontSize',fs);
grid on; box on;
xlabel('h','FontSize',fs+1,'FontWeight','bold');
ylabel('|||e|||_{a_{\alpha}}','FontSize',fs+1,'FontWeight','bold');
title('Weighted energy error','FontSize',fs+1,'FontWeight','bold');
legend('Location','southwest','FontSize',8,'NumColumns',2);

% --- Panel 3: Condition number ---
subplot(1,3,3); hold on;
for ai=1:3
    loglog(h, squeeze(res1(ai,:,3)), [mk{ai} '-'], ...
        'Color',cm{ai},'LineWidth',lw,'MarkerSize',9, ...
        'MarkerFaceColor',cm{ai}, ...
        'DisplayName',sprintf('\\alpha=%.2f',al(ai)));
end
% Reference O(h^{-2}) anchored at coarsest mesh
v0 = squeeze(res1(1,1,3));
loglog(hr, v0*(hr/h(1)).^(-2), 'k--','LineWidth',1.4,'DisplayName','O(h^{-2})');
set(gca,'XDir','reverse','XScale','log','YScale','log','FontSize',fs);
grid on; box on;
xlabel('h','FontSize',fs+1,'FontWeight','bold');
ylabel('\kappa(K_{\rm free})','FontSize',fs+1,'FontWeight','bold');
title('Condition number','FontSize',fs+1,'FontWeight','bold');
legend('Location','northeast','FontSize',8);
sgtitle('Config 1 — u = r^{\alpha}cos(\alpha\theta), \alpha \in \{0.30, 0.60, 0.90\}', ...
    'FontSize',13,'FontWeight','bold');

% =========================================================
% Fig 2 — Config 2: inclined crack, log-log
% =========================================================
alpha2 = 0.60;
figure('Color','w','Name','Config2','Position',[70 70 1050 420]);

subplot(1,3,1); hold on;
loglog(h, res2(:,1), 'o-','Color',cm{1},'LineWidth',lw,'MarkerSize',9, ...
    'MarkerFaceColor',cm{1},'DisplayName','XPOWFEM');
v0 = res2(end,1);
loglog(hr, v0*(hr/h(end)).^(1+alpha2), 'k--','LineWidth',1.4, ...
    'DisplayName',sprintf('O(h^{%.2f})',1+alpha2));
set(gca,'XDir','reverse','XScale','log','YScale','log','FontSize',fs);
grid on; box on;
xlabel('h','FontSize',fs+1,'FontWeight','bold');
ylabel('||e||_{L^2_{\alpha}}','FontSize',fs+1,'FontWeight','bold');
title('Weighted L^2','FontSize',fs+1,'FontWeight','bold');
legend('Location','southwest','FontSize',9);

subplot(1,3,2); hold on;
loglog(h, res2(:,2), 's-','Color',cm{2},'LineWidth',lw,'MarkerSize',9, ...
    'MarkerFaceColor',cm{2},'DisplayName','XPOWFEM');
v0 = res2(end,2);
loglog(hr, v0*(hr/h(end)).^alpha2, 'k--','LineWidth',1.4, ...
    'DisplayName',sprintf('O(h^{%.2f})',alpha2));
set(gca,'XDir','reverse','XScale','log','YScale','log','FontSize',fs);
grid on; box on;
xlabel('h','FontSize',fs+1,'FontWeight','bold');
ylabel('|||e|||_{a_{\alpha}}','FontSize',fs+1,'FontWeight','bold');
title('Weighted energy','FontSize',fs+1,'FontWeight','bold');
legend('Location','southwest','FontSize',9);

subplot(1,3,3); hold on;
loglog(h, res2(:,3), 'd-','Color',cm{3},'LineWidth',lw,'MarkerSize',9, ...
    'MarkerFaceColor',cm{3},'DisplayName','XPOWFEM');
v0 = res2(1,3);
loglog(hr, v0*(hr/h(1)).^(-2), 'k--','LineWidth',1.4,'DisplayName','O(h^{-2})');
set(gca,'XDir','reverse','XScale','log','YScale','log','FontSize',fs);
grid on; box on;
xlabel('h','FontSize',fs+1,'FontWeight','bold');
ylabel('\kappa(K_{\rm free})','FontSize',fs+1,'FontWeight','bold');
title('Condition number','FontSize',fs+1,'FontWeight','bold');
legend('Location','northeast','FontSize',9);
sgtitle('Config 2 — Inclined crack 45\circ, \alpha=0.60, S at corner', ...
    'FontSize',13,'FontWeight','bold');

% =========================================================
% Fig 3 — Config 3: curved crack, log-log
% =========================================================
alpha3 = 0.50; s3 = (alpha3+1)/2;
c3 = [0.49 0.18 0.56];
figure('Color','w','Name','Config3','Position',[90 90 1050 420]);

subplot(1,3,1); hold on;
loglog(h, res3(:,1), 'o-','Color',c3,'LineWidth',lw,'MarkerSize',9, ...
    'MarkerFaceColor',c3,'DisplayName','XPOWFEM');
v0 = res3(end,1);
loglog(hr, v0*(hr/h(end)).^(1+s3), 'k--','LineWidth',1.4, ...
    'DisplayName',sprintf('O(h^{%.2f})',1+s3));
set(gca,'XDir','reverse','XScale','log','YScale','log','FontSize',fs);
grid on; box on;
xlabel('h','FontSize',fs+1,'FontWeight','bold');
ylabel('||e||_{L^2_{\alpha}}','FontSize',fs+1,'FontWeight','bold');
title('Weighted L^2  (\alpha=0.50)','FontSize',fs+1,'FontWeight','bold');
legend('Location','southwest','FontSize',9);

subplot(1,3,2); hold on;
loglog(h, res3(:,2), 's-','Color',c3,'LineWidth',lw,'MarkerSize',9, ...
    'MarkerFaceColor',c3,'DisplayName','XPOWFEM');
v0 = res3(end,2);
loglog(hr, v0*(hr/h(end)).^s3, 'k--','LineWidth',1.4, ...
    'DisplayName',sprintf('O(h^{%.2f})',s3));
set(gca,'XDir','reverse','XScale','log','YScale','log','FontSize',fs);
grid on; box on;
xlabel('h','FontSize',fs+1,'FontWeight','bold');
ylabel('|||e|||_{a_{\alpha}}','FontSize',fs+1,'FontWeight','bold');
title('Weighted energy','FontSize',fs+1,'FontWeight','bold');
legend('Location','southwest','FontSize',9);

subplot(1,3,3); hold on;
loglog(h, res3(:,3), 'd-','Color',c3,'LineWidth',lw,'MarkerSize',9, ...
    'MarkerFaceColor',c3,'DisplayName','XPOWFEM');
v0 = res3(1,3);
loglog(hr, v0*(hr/h(1)).^(-2), 'k--','LineWidth',1.4,'DisplayName','O(h^{-2})');
set(gca,'XDir','reverse','XScale','log','YScale','log','FontSize',fs);
grid on; box on;
xlabel('h','FontSize',fs+1,'FontWeight','bold');
ylabel('\kappa(K_{\rm free})','FontSize',fs+1,'FontWeight','bold');
title('Condition number','FontSize',fs+1,'FontWeight','bold');
legend('Location','northeast','FontSize',9);
sgtitle('Config 3 — Curved crack, A=diag(2,1), \alpha=0.50', ...
    'FontSize',13,'FontWeight','bold');

% =========================================================
% Fig 4 — Convergence Summary (log-log)
% =========================================================
figure('Color','w','Name','Summary','Position',[110 50 1150 500]);

subplot(1,2,1); hold on;
for ai=1:3
    loglog(h, squeeze(res1(ai,:,1)), [mk{ai} '-'],'Color',cm{ai},'LineWidth',lw, ...
        'MarkerSize',8,'MarkerFaceColor',cm{ai}, ...
        'DisplayName',sprintf('C1  \\alpha=%.2f',al(ai)));
end
loglog(h, res2(:,1), 'v--','Color',[0 0.55 0],'LineWidth',lw,'MarkerSize',8, ...
    'MarkerFaceColor',[0 0.55 0],'DisplayName','C2  \alpha=0.60');
loglog(h, res3(:,1), 'p--','Color',c3,'LineWidth',lw,'MarkerSize',8, ...
    'MarkerFaceColor',c3,'DisplayName','C3  \alpha=0.50');
set(gca,'XDir','reverse','XScale','log','YScale','log','FontSize',fs);
grid on; box on;
xlabel('h','FontSize',fs+1,'FontWeight','bold');
ylabel('||e||_{L^2_{\alpha}}','FontSize',fs+1,'FontWeight','bold');
title('Weighted L^2 errors — all configurations','FontSize',fs+1,'FontWeight','bold');
legend('Location','southwest','FontSize',9);

subplot(1,2,2); hold on;
for ai=1:3
    loglog(h, squeeze(res1(ai,:,2)), [mk{ai} '-'],'Color',cm{ai},'LineWidth',lw, ...
        'MarkerSize',8,'MarkerFaceColor',cm{ai}, ...
        'DisplayName',sprintf('C1  \\alpha=%.2f',al(ai)));
end
loglog(h, res2(:,2), 'v--','Color',[0 0.55 0],'LineWidth',lw,'MarkerSize',8, ...
    'MarkerFaceColor',[0 0.55 0],'DisplayName','C2  \alpha=0.60');
loglog(h, res3(:,2), 'p--','Color',c3,'LineWidth',lw,'MarkerSize',8, ...
    'MarkerFaceColor',c3,'DisplayName','C3  \alpha=0.50');
set(gca,'XDir','reverse','XScale','log','YScale','log','FontSize',fs);
grid on; box on;
xlabel('h','FontSize',fs+1,'FontWeight','bold');
ylabel('|||e|||_{a_{\alpha}}','FontSize',fs+1,'FontWeight','bold');
title('Weighted energy errors — all configurations','FontSize',fs+1,'FontWeight','bold');
legend('Location','southwest','FontSize',9);
sgtitle('XPOWFEM — Section 6: Convergence Summary','FontSize',14,'FontWeight','bold');

% =========================================================
% Fig 5 — Fredholm stability (semilogx, reverse)
% =========================================================
figure('Color','w','Name','Fredholm','Position',[130 130 600 460]);
semilogx(h, bv, 'ko-','LineWidth',2.2,'MarkerSize',10,'MarkerFaceColor','k', ...
    'DisplayName','\beta_h');
hold on;
yline(min(bv), 'r--','LineWidth',1.8,'Label','\beta^* (lower bound)', ...
    'LabelHorizontalAlignment','left','FontSize',10);
set(gca,'XDir','reverse','FontSize',fs);
grid on; box on;
ylim([0, 1.4*max(bv+eps)]);
xlabel('h','FontSize',fs+1,'FontWeight','bold');
ylabel('\beta_h','FontSize',fs+1,'FontWeight','bold');
title('Discrete inf-sup constant \beta_h  (Config 1, \alpha=0.60)', ...
    'FontSize',fs+1,'FontWeight','bold');
legend('Location','northwest','FontSize',10);
% Annotation box
ax = gca;
text(0.97, 0.50, ...
    sprintf('min \\beta_h = %.4f\nmax \\beta_h = %.4f\nratio = %.4f', ...
    min(bv), max(bv), min(bv)/max(bv)), ...
    'Units','normalized','HorizontalAlignment','right', ...
    'VerticalAlignment','middle','FontSize',10, ...
    'BackgroundColor','w','EdgeColor',[0.5 0.5 0.5],'Margin',5);
end
