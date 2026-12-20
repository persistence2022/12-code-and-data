function value=mechanical_hash(file)
md=java.security.MessageDigest.getInstance('SHA-256');fid=fopen(file,'rb');assert(fid>0);c=onCleanup(@()fclose(fid));
while ~feof(fid),md.update(fread(fid,4*1024*1024,'*uint8'));end
value=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
