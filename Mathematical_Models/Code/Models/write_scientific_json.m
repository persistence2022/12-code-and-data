function write_scientific_json(path,obj)
fid=fopen(path,'w','n','UTF-8');assert(fid>=0,"Cannot create JSON output");
cl=onCleanup(@()fclose(fid));
fprintf(fid,'%s\n',jsonencode(obj,PrettyPrint=true));
end
