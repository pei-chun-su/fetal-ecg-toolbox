cd '/home/collabor/magine/Downloads/Code Archive2/fecgsyn';
[old_path]=which('FECGSYN_UI');if(~isempty(old_path)) rmpath(old_path(1:end-12)); end
fecgsyn_url='https://github.com/fernandoandreotti/fecgsyn/archive/master.zip';
urlwrite(fecgsyn_url,'fecgsyn_toolbox.zip');
unzip('fecgsyn_toolbox.zip');
cd fecgsyn-master
addpath(genpath(pwd))
savepath