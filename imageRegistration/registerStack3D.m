function [T,score] = registerStack3D(ref,img,maxShift)
%REGISTERSTACK3D  Translation between two 3D stacks (stage drift), subpixel.
%
% [T,score] = registerStack3D(ref,img,maxShift)
%   ref, img   (y,x,z) stacks of the same size;  score: correlation at the peak
% T=[x y z] in voxels: img(p+T) ~ ref(p). maxShift=[x y z] voxels.
% Cross-correlation of both stacks (peak found on the full-resolution grid),
% then a local quadratic fit. Beads far from the cell dominate the peak.
a=double(ref); b=double(img);
a=min(a,prct(a,99.9)); b=min(b,prct(b,99.9)); a=a-mean(a(:)); b=b-mean(b(:));
n=size(a); if numel(n)<3, n(3)=1; end
m=2.^nextpow2(n+maxShift([2 1 3])); 
C=real(ifftn(conj(fftn(a,m)).*fftn(b,m)));
M=ceil(maxShift([2 1 3])); M(n==1)=0;
idx=cell(1,3); for d=1:3, idx{d}=mod(-M(d):M(d),m(d))+1; end
C=C(idx{:})/sqrt(sum(a(:).^2)*sum(b(:).^2));
[score,i]=max(C(:)); [y,x,z]=ind2sub(size(C),i);
o=subpixelPeak3D(C,[y x z]);
T=[x+o(2)-M(2)-1, y+o(1)-M(1)-1, z+o(3)-M(3)-1];
end
function v=prct(a,q), s=sort(a(:)); v=s(max(1,round(q/100*numel(s)))); end
