function bad = detectVectorFieldOutliers3D(pos,vec,k,thr,noise)
%DETECTVECTORFIELDOUTLIERS3D  Normalised median test for a 3-component vector field.
%
% bad = detectVectorFieldOutliers3D(pos,vec,k,thr,noise)
%   pos    n x 2 or n x 3 positions; the k nearest neighbours are taken from these columns
%   vec    n x 3 vectors, NaN = missing (always returned as bad)
%   k      number of neighbours (default 10);  thr  threshold (default 3)
%   noise  [x y z] measurement precision in the unit of vec, so that z may be noisier
%          than x and y (default 0.1 pixel: [0.1 0.1 0.1])
%   bad    n x 1 logical
% A vector is rejected if, on any axis, its distance from the neighbours' median exceeds
% thr*(median residual of the neighbours + noise). Westerweel & Scarano 2005, Exp Fluids.
% 2-component version: detectVectorFieldOutliers.
if nargin<3||isempty(k), k=10; end
if nargin<4||isempty(thr), thr=3; end
if nargin<5||isempty(noise), noise=[0.1 0.1 0.1]; end
bad=any(isnan(vec),2); ok=find(~bad); n=numel(ok); if n<5, return; end
p=pos(ok,:); v=vec(ok,:); k=min(k,n-1); r=zeros(n,3); N=zeros(n,k);
for i=1:n
    d=sum(bsxfun(@minus,p,p(i,:)).^2,2); d(i)=inf; [~,o]=sort(d); N(i,:)=o(1:k);
end
for a=1:3
    x=v(:,a); V=reshape(x(N),n,k); m=median(V,2);
    s=median(abs(bsxfun(@minus,V,m)),2); r(:,a)=abs(x-m)./(s+noise(a));
end
bad(ok(any(r>thr,2)))=true;
end
