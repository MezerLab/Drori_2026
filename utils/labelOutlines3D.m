function seg = labelOutlines3D(seg)

labels = unique(seg(seg~=0));

se = strel("sphere",1);
for ll = 1:length(labels)
    lbl = labels(ll);
    msk = seg;
    msk(msk~=lbl) = 0;
    msk_erode = imerode(msk,se);
    msk(msk_erode>0) = 0;
    seg(seg==lbl) = msk(seg==lbl);
end