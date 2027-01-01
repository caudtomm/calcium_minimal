load('fish1.mat')

fish1.locations = fish1.locations.setDrive('/tachyon/');

singletrial_meta = fish1.loadSingletrialMeta();
save(fullfiletol(fish1.locations.subject_datapath,'singletrial_meta.mat'),'singletrial_meta','-v7.3');

fish1.singletrial_meta = cell(size(singletrial_meta));
fish1.singletrial_meta(1) = singletrial_meta(1);
fish1.save2mat(true)

clear singletrial_meta fish1