function o = subpixelPeak3D(C,i)
%SUBPIXELPEAK3D  Offset [dy dx dz] of the maximum near voxel i=[y x z].
% Three-point Gaussian fit on every axis (parabola if a value is <= 0).
o=[0 0 0];
for d=1:3
    if size(C,d)<3 || i(d)==1 || i(d)==size(C,d), continue; end
    a=i; b=i; a(d)=a(d)-1; b(d)=b(d)+1;
    v=[C(a(1),a(2),a(3)) C(i(1),i(2),i(3)) C(b(1),b(2),b(3))];
    if all(v>0), v=log(v); end
    q=v(1)-2*v(2)+v(3); if q<0, o(d)=max(-0.5,min(0.5,0.5*(v(1)-v(3))/q)); end
end
end
