function [vec,score,fit,grad] = trackTemplates3D(ref,img,pos,o,guess,grad0)
%TRACKTEMPLATES3D  Displacement of points between two 3D stacks by template matching.
% 3D counterpart of trackStackFlow for one pair of stacks (beads, speckles, texture).
%
% [vec,score,fit,grad]=trackTemplates3D(ref,img,pos,o,guess,grad0)
%   pos    beads [x y z] in voxels of ref;  vec: displacement in voxels, NaN = failed
%   o      .half   template half size [x y z] voxels
%          .init   first search radius,  .max  largest search radius (voxels)
%          .sigCrit   2nd peak / 1st peak must be below this (e.g. 0.8)
%          .minScore  smallest accepted correlation (e.g. 0.4)
%          .refine (optional) half size of the box of the subpixel step: least-squares
%          fit of displacement + local strain (first-order volume correlation)
%   guess  (optional) n x 3 initial displacement in voxels
%   grad0  (optional) n x 9 predicted displacement gradient (columns d/dx, d/dy, d/dz,
%          voxel per voxel). Then the stack is unwarped by guess+grad0 before matching and
%          only a small residual (2 voxels) is searched: used where the strain is large.
%   score  peak of the cross-correlation;  fit: correlation of the subpixel box after the
%          deformation fit (0 = no fit);  grad: n x 9 fitted gradient
%
% As in the 2D package: a box around every bead of the reference is compared with
% the deformed stack by normalised cross-correlation; the search range grows until
% the best peak is significant against the second one; then subpixel interpolation.
% If all ranges fail, a 1.5x larger box is tried once.
% The strain terms matter: a rigid box averages the displacement over its volume and
% under-estimates it next to adhesions, where the gradient is steep.
n=size(pos,1); vec=nan(n,3); score=nan(n,1); fit=zeros(n,1); grad=zeros(n,9);
if nargin<5||isempty(guess), guess=zeros(n,3); end
warped=nargin>5&&~isempty(grad0); if ~warped, grad0=zeros(n,9); end
ref=double(ref); img=double(img); half=round(o.half); h2=round(1.5*o.half);
r0=round(o.init); rM=round(o.max);
fine=isfield(o,'refine') && ~isempty(o.refine); hr=[2 2 2]; if fine, hr=max(round(o.refine),2); end
parfor i=1:n
    q=0; G=grad0(i,:);
    if warped
        [v,s]=trackWarped(ref,img,round(pos(i,:)),guess(i,:),G,hr);
    else
        [v,s]=trackOne(ref,img,pos(i,:),guess(i,:),half,r0,rM,o);
        if any(isnan(v)), [v,s]=trackOne(ref,img,pos(i,:),guess(i,:),h2,r0,rM,o); end
    end
    if fine && ~any(isnan(v)), [v,q,G]=fitAffine(ref,img,round(pos(i,:)),v,hr,G); end
    vec(i,:)=v; score(i)=s; fit(i)=q; grad(i,:)=G;
end
end

function [v,s]=trackOne(ref,img,p,g,h,r,rM,o)
v=[NaN NaN NaN]; s=NaN; sz=[size(ref,2) size(ref,1) size(ref,3)];
c=round(p); lo=max(1,c-h); hi=min(sz,c+h);
if any(c<1|c>sz) || any(c(1:2)-h(1:2)<1) || any(c(1:2)+h(1:2)>sz(1:2)), return; end
if any(hi(3)-lo(3)<2), return; end
A=ref(lo(2):hi(2),lo(1):hi(1),lo(3):hi(3)); A=A-mean(A(:)); nA=sqrt(sum(A(:).^2));
if nA==0, return; end
g=round(g); r=min(r,rM);
while true
    a=max(lo+g-r,1); b=min(hi+g+r,sz);              % region of img that is searched
    if any(b-a<hi-lo), return; end
    B=img(a(2):b(2),a(1):b(1),a(3):b(3));
    C=ncc(A,nA,B); [m,i]=max(C(:)); q=[1 1 1]; [q(1),q(2),q(3)]=ind2sub(size(C),i);
    sc=[size(C,1) size(C,2) size(C,3)];
    inside=all(q([2 1])>1 & q([2 1])<sc([2 1])) && (sc(3)<3 || (q(3)>1 && q(3)<sc(3)));
    if inside && m>=o.minScore
        D=C; w=max(2,round(h/3));                   % suppress the main peak, take the 2nd
        D(max(1,q(1)-w(2)):min(sc(1),q(1)+w(2)),max(1,q(2)-w(1)):min(sc(2),q(2)+w(1)), ...
          max(1,q(3)-w(3)):min(sc(3),q(3)+w(3)))=-1;
        if max(D(:))<o.sigCrit*m
            f=subpixelPeak3D(C,q); v=(a-lo)+[q(2)-1+f(2),q(1)-1+f(1),q(3)-1+f(3)]; s=m; return;
        end
    end
    if all(r>=rM), return; end
    r=min(2*r,rM);
end
end

function [v,s]=trackWarped(R,I,c,g,G,h)
% Matching after removing the predicted deformation x -> x+g+G*(x-c) from the stack
v=[NaN NaN NaN]; s=NaN; m=[2 2 2]; n=[size(R,2) size(R,1) size(R,3)];
lo=max(1,c-h); hi=min(n,c+h); if any(hi-lo<2), return; end
A=R(lo(2):hi(2),lo(1):hi(1),lo(3):hi(3)); A=A-mean(A(:)); nA=sqrt(sum(A(:).^2)); if nA==0, return; end
[X,Y,Z]=meshgrid((lo(1)-m(1):hi(1)+m(1))-c(1),(lo(2)-m(2):hi(2)+m(2))-c(2),(lo(3)-m(3):hi(3)+m(3))-c(3));
D=[X(:) Y(:) Z(:)]; F=eye(3)+reshape(G,3,3); [W,ok]=cubic3(I,bsxfun(@plus,D*F',c+g));
if mean(ok)<0.6, return; end
W(~ok)=mean(W(ok)); C=ncc(A,nA,reshape(W,size(X))); [s,i]=max(C(:)); q=[1 1 1];
[q(1),q(2),q(3)]=ind2sub(size(C),i); f=subpixelPeak3D(C,q); e=[q(2)+f(2) q(1)+f(1) q(3)+f(3)]-1-m;
v=g+(F*e')';
end

function C=ncc(A,nA,B)
% "valid" normalised cross-correlation of template A (zero mean) with region B
B=B-mean(B(:)); a=[size(A,1) size(A,2) size(A,3)]; b=[size(B,1) size(B,2) size(B,3)];
F=real(ifftn(conj(fftn(A,b)).*fftn(B))); e=b-a+1;
F=F(1:e(1),1:e(2),1:e(3));
S1=box(B,a); S2=box(B.^2,a); V=S2-S1.^2/prod(a);
C=F./(nA*sqrt(max(V,eps*max(S2(:)))));
end
function S=box(X,a)
S=X;
for d=1:3
    sh=[1 1 1]; sh(1:max(ndims(S),2))=size(S); z=sh; z(d)=1;
    S=cat(d,zeros(z),cumsum(S,d)); n=sh(d)+1; k=a(d);
    if d==1, S=S(k+1:n,:,:)-S(1:n-k,:,:);
    elseif d==2, S=S(:,k+1:n,:)-S(:,1:n-k,:);
    else, S=S(:,:,k+1:n)-S(:,:,1:n-k); end
end
end

function [v,zn,G]=fitAffine(R,I,c,v0,h,G0)
% Gauss-Newton fit of I(p+v+A*(p-c)) = gain*R(p)+offset around the reference voxel c
% (Hessian from the reference, as in inverse-compositional digital volume correlation).
v=v0; zn=0; G=G0; n=[size(R,2) size(R,1) size(R,3)]; lo=max(2,c-h); hi=min(n-1,c+h);
if any(hi-lo<2), return; end
x=lo(1):hi(1); y=lo(2):hi(2); z=lo(3):hi(3); T=R(y,x,z);
gx=(R(y,x+1,z)-R(y,x-1,z))/2; gy=(R(y+1,x,z)-R(y-1,x,z))/2; gz=(R(y,x,z+1)-R(y,x,z-1))/2;
[X,Y,Z]=meshgrid(x-c(1),y-c(2),z-c(3)); X=X(:); Y=Y(:); Z=Z(:);
w=exp(-0.5*((X/(0.8*h(1))).^2+(Y/(0.8*h(2))).^2+(Z/(0.8*h(3))).^2));  % soft window
g=[gx(:) gy(:) gz(:)]; T=T(:);
J=[g bsxfun(@times,g,X) bsxfun(@times,g,Y) bsxfun(@times,g,Z) T ones(size(T))];
Jw=bsxfun(@times,J,w); H=Jw'*J; H=H+1e-3*diag(diag(H)); q=[v G0]';
for it=1:8
    P=[X+c(1)+q(1)+q(4)*X+q(7)*Y+q(10)*Z, Y+c(2)+q(2)+q(5)*X+q(8)*Y+q(11)*Z, Z+c(3)+q(3)+q(6)*X+q(9)*Y+q(12)*Z];
    [W,ok]=cubic3(I,P); if mean(ok)<0.9, return; end
    k=w.*ok; W(~ok)=T(~ok); mW=sum(k.*W)/sum(k); mT=sum(k.*T)/sum(k);
    a=sum(k.*(W-mW).*(T-mT))/sum(k.*(T-mT).^2); if ~(a>0.1), return; end
    z=a*sqrt(sum(k.*(T-mT).^2)/sum(k.*(W-mW).^2));                  % correlation
    e=(T-mT)-(W-mW)/a; d=H\(Jw'*(e.*ok)); q=q+d(1:12);
    if max(abs(d(1:3)))<2e-3, break; end
end
if all(abs(q(1:3)'-v0)<1.5) && all(abs(q(4:12)'-G0)<0.5) && all(abs(q(4:12))<1.2), v=q(1:3)'; G=q(4:12)'; zn=z; end
end

function [V,ok]=cubic3(I,P)
% Catmull-Rom interpolation at P=[x y z] (voxels)
ny=size(I,1); nx=size(I,2); nz=size(I,3); f=floor(P); t=P-f;
ok=f(:,1)>1&f(:,1)<nx-1&f(:,2)>1&f(:,2)<ny-1&f(:,3)>1&f(:,3)<nz-1;
f(:,1)=min(max(f(:,1),2),nx-2); f(:,2)=min(max(f(:,2),2),ny-2); f(:,3)=min(max(f(:,3),2),nz-2);
B=@(t)[-0.5*t+t.^2-0.5*t.^3, 1-2.5*t.^2+1.5*t.^3, 0.5*t+2*t.^2-1.5*t.^3, -0.5*t.^2+0.5*t.^3];
bx=B(t(:,1)); by=B(t(:,2)); bz=B(t(:,3)); id=f(:,2)+(f(:,1)-1)*ny+(f(:,3)-1)*ny*nx; V=0;
for k=-1:2
    Vk=0;
    for j=-1:2
        o=id+j*ny+k*ny*nx;
        Vk=Vk+bx(:,j+2).*(by(:,1).*I(o-1)+by(:,2).*I(o)+by(:,3).*I(o+1)+by(:,4).*I(o+2));
    end
    V=V+bz(:,k+2).*Vk;
end
end
