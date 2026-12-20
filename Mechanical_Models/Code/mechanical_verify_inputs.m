function mechanical_verify_inputs(root)
M=jsondecode(fileread(fullfile(root,'Protocol','file_manifest.json')));
for k=1:numel(M.files)
 p=fullfile(root,M.files(k).path);assert(strcmp(mechanical_hash(p),M.files(k).sha256),'Input changed: %s',M.files(k).path);
end
end
