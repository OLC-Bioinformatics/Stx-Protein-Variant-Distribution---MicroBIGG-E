#!/usr/bin/env python
# PYTHON_ARGCOMPLETE_OK

import csv
import os.path

import pandas
import argparse
import argcomplete
import regex as re
import numpy as np
from regex import search


#descriptions and argument assignment
parser = argparse.ArgumentParser(description='Counts abundance of Stx alleles for each isolation source ')
parser = argparse.ArgumentParser(description='details',
        usage='use "%(prog)s --help" for more information',
        formatter_class=argparse.RawTextHelpFormatter)
parser.add_argument('-g', dest='genus', type=str, required=True, help="""Name of genus/organism to count""")
parser.add_argument('--info', default=None,
                   help='''
                   Counts for NCBI PathogenFinder/MicroBIGG-E Datasheets
                   
                   Please cite "Clarke et al., 2026 (Under Review)
                   
                   and
                   
                   "Cooper, A. L., Wong, A., Tamber, S., Blais, B. W., & Carrillo, C. D. (2024). 
                   Analysis of Antimicrobial Resistance in Bacterial Pathogens Recovered from Food and Human Sources: 
                   Insights from 639,087 Bacterial Whole-Genome Sequences in the NCBI Pathogen Detection Database. 
                   Microorganisms, 12(4), 709. https://doi.org/10.3390/microorganisms12040709"

                   Input should be in csv format
                   ''')
parser.add_argument('-i', dest='infile', type=str, required=True, help="""Input Filename.csv""")
#parser.add_argument('-o', dest='outfile', type=str, default="counts_output.csv", help="""Output Filename.csv""")
argcomplete.autocomplete(parser)
args = parser.parse_args()


#the gene-allele combinations
profileslist = ['Stx1a','Stx1d','Stx1e','Stx1c','Stx2acd','Stx2c','Stx2d','Stx2h','Stx2i','Stx2l','Stx2m','Stx2n','Stx2o','Stx2a-Stx2f_chimera','Stx2a','Stx2b','Stx2e','Stx2f','Stx2g','Stx2j','Stx2k']

sourcelist = ['Animal','Animal feed','Human clinical','Food', 'Environmental','Other', 'Not Provided']

alleleslist = ['Stx1a_10','Stx1a_100','Stx1a_101','Stx1a_102','Stx1a_103','Stx1a_104','Stx1a_105','Stx1a_106','Stx1a_107','Stx1a_108','Stx1a_109','Stx1a_11','Stx1a_110','Stx1a_111','Stx1a_112','Stx1a_113','Stx1a_114','Stx1a_115','Stx1a_116','Stx1a_117','Stx1a_118','Stx1a_119','Stx1a_120','Stx1a_121','Stx1a_122','Stx1a_123','Stx1a_124','Stx1a_125','Stx1a_126','Stx1a_127','Stx1a_128','Stx1a_129','Stx1a_130','Stx1a_131','Stx1a_132','Stx1a_133','Stx1a_134','Stx1a_135','Stx1a_136','Stx1a_137','Stx1a_138','Stx1a_139','Stx1a_14','Stx1a_140','Stx1a_141','Stx1a_142','Stx1a_143','Stx1a_144','Stx1a_145','Stx1a_146','Stx1a_147','Stx1a_148','Stx1a_149','Stx1a_15','Stx1a_150','Stx1a_151','Stx1a_152','Stx1a_153','Stx1a_154','Stx1a_155','Stx1a_156','Stx1a_157','Stx1a_158','Stx1a_159','Stx1a_16','Stx1a_160','Stx1a_161','Stx1a_162','Stx1a_163','Stx1a_164','Stx1a_165','Stx1a_166','Stx1a_167','Stx1a_168','Stx1a_17','Stx1a_173','Stx1a_174','Stx1a_175','Stx1a_176','Stx1a_177','Stx1a_178','Stx1a_179','Stx1a_18','Stx1a_182','Stx1a_183','Stx1a_184','Stx1a_185','Stx1a_186','Stx1a_187','Stx1a_188','Stx1a_189','Stx1a_19','Stx1a_190','Stx1a_191','Stx1a_192','Stx1a_193','Stx1a_194','Stx1a_196','Stx1a_197','Stx1a_198','Stx1a_199','Stx1a_20','Stx1a_200','Stx1a_201','Stx1a_203','Stx1a_204','Stx1a_205','Stx1a_206','Stx1a_207','Stx1a_208','Stx1a_209','Stx1a_21','Stx1a_210','Stx1a_211','Stx1a_212','Stx1a_213','Stx1a_214','Stx1a_215','Stx1a_216','Stx1a_217','Stx1a_218','Stx1a_219','Stx1a_220','Stx1a_221','Stx1a_223','Stx1a_224','Stx1a_225','Stx1a_226','Stx1a_227','Stx1a_228','Stx1a_229','Stx1a_230','Stx1a_231','Stx1a_232','Stx1a_233','Stx1a_234','Stx1a_235','Stx1a_236','Stx1a_237','Stx1a_238','Stx1a_239','Stx1a_24','Stx1a_240','Stx1a_241','Stx1a_242','Stx1a_243','Stx1a_244','Stx1a_245','Stx1a_246','Stx1a_247','Stx1a_248','Stx1a_249','Stx1a_250','Stx1a_251','Stx1a_252','Stx1a_253','Stx1a_254','Stx1a_255','Stx1a_256','Stx1a_257','Stx1a_258','Stx1a_259','Stx1a_260','Stx1a_261','Stx1a_262','Stx1a_263','Stx1a_264','Stx1a_265','Stx1a_266','Stx1a_267','Stx1a_268','Stx1a_269','Stx1a_270','Stx1a_271','Stx1a_272','Stx1a_273','Stx1a_274','Stx1a_275','Stx1a_276','Stx1a_277','Stx1a_278','Stx1a_279','Stx1a_280','Stx1a_281','Stx1a_282','Stx1a_283','Stx1a_284','Stx1a_285','Stx1a_286','Stx1a_287','Stx1a_288','Stx1a_289','Stx1a_29','Stx1a_290','Stx1a_291','Stx1a_292','Stx1a_293','Stx1a_294','Stx1a_295','Stx1a_297','Stx1a_298','Stx1a_299','Stx1a_30','Stx1a_300','Stx1a_301','Stx1a_302','Stx1a_303','Stx1a_304','Stx1a_305','Stx1a_306','Stx1a_307','Stx1a_308','Stx1a_309','Stx1a_31','Stx1a_310','Stx1a_311','Stx1a_312','Stx1a_313','Stx1a_314','Stx1a_315','Stx1a_316','Stx1a_317','Stx1a_318','Stx1a_319','Stx1a_32','Stx1a_320','Stx1a_321','Stx1a_322','Stx1a_323','Stx1a_324','Stx1a_325','Stx1a_326','Stx1a_327','Stx1a_328','Stx1a_329','Stx1a_33','Stx1a_330','Stx1a_331','Stx1a_332','Stx1a_333','Stx1a_334','Stx1a_335','Stx1a_336','Stx1a_337','Stx1a_338','Stx1a_339','Stx1a_340','Stx1a_341','Stx1a_342','Stx1a_343','Stx1a_344','Stx1a_346','Stx1a_347','Stx1a_348','Stx1a_349','Stx1a_35','Stx1a_350','Stx1a_351','Stx1a_352','Stx1a_353','Stx1a_354','Stx1a_355','Stx1a_356','Stx1a_357','Stx1a_358','Stx1a_359','Stx1a_36','Stx1a_360','Stx1a_361','Stx1a_362','Stx1a_363','Stx1a_364','Stx1a_365','Stx1a_366','Stx1a_367','Stx1a_368','Stx1a_369','Stx1a_370','Stx1a_371','Stx1a_372','Stx1a_373','Stx1a_374','Stx1a_375','Stx1a_376','Stx1a_377','Stx1a_378','Stx1a_379','Stx1a_380','Stx1a_381','Stx1a_382','Stx1a_383','Stx1a_384','Stx1a_385','Stx1a_386','Stx1a_387','Stx1a_388','Stx1a_389','Stx1a_39','Stx1a_390','Stx1a_391','Stx1a_392','Stx1a_393','Stx1a_394','Stx1a_395','Stx1a_396','Stx1a_397','Stx1a_398','Stx1a_399','Stx1a_40','Stx1a_400','Stx1a_401','Stx1a_402','Stx1a_403','Stx1a_404','Stx1a_41','Stx1a_42','Stx1a_428','Stx1a_43','Stx1a_44','Stx1a_444','Stx1a_449','Stx1a_45','Stx1a_450','Stx1a_451','Stx1a_453','Stx1a_454','Stx1a_455','Stx1a_456','Stx1a_458','Stx1a_459','Stx1a_46','Stx1a_460','Stx1a_461','Stx1a_462','Stx1a_463','Stx1a_464','Stx1a_465','Stx1a_468','Stx1a_469','Stx1a_47','Stx1a_470','Stx1a_473','Stx1a_477','Stx1a_48','Stx1a_482','Stx1a_49','Stx1a_496','Stx1a_497','Stx1a_498','Stx1a_5','Stx1a_50','Stx1a_509','Stx1a_51','Stx1a_514','Stx1a_515','Stx1a_516','Stx1a_517','Stx1a_518','Stx1a_52','Stx1a_520','Stx1a_522','Stx1a_523','Stx1a_524','Stx1a_525','Stx1a_526','Stx1a_527','Stx1a_528','Stx1a_529','Stx1a_53','Stx1a_530','Stx1a_531','Stx1a_532','Stx1a_533','Stx1a_534','Stx1a_535','Stx1a_536','Stx1a_537','Stx1a_538','Stx1a_539','Stx1a_54','Stx1a_540','Stx1a_541','Stx1a_542','Stx1a_543','Stx1a_544','Stx1a_545','Stx1a_546','Stx1a_547','Stx1a_548','Stx1a_549','Stx1a_55','Stx1a_550','Stx1a_551','Stx1a_552','Stx1a_553','Stx1a_554','Stx1a_555','Stx1a_556','Stx1a_557','Stx1a_558','Stx1a_559','Stx1a_56','Stx1a_560','Stx1a_561','Stx1a_562','Stx1a_563','Stx1a_564','Stx1a_565','Stx1a_566','Stx1a_567','Stx1a_568','Stx1a_569','Stx1a_57','Stx1a_570','Stx1a_571','Stx1a_572','Stx1a_573','Stx1a_574','Stx1a_575','Stx1a_576','Stx1a_577','Stx1a_578','Stx1a_579','Stx1a_58','Stx1a_580','Stx1a_581','Stx1a_582','Stx1a_583','Stx1a_584','Stx1a_585','Stx1a_586','Stx1a_587','Stx1a_588','Stx1a_589','Stx1a_59','Stx1a_590','Stx1a_591','Stx1a_592','Stx1a_593','Stx1a_594','Stx1a_595','Stx1a_596','Stx1a_597','Stx1a_598','Stx1a_599','Stx1a_600','Stx1a_601','Stx1a_602','Stx1a_603','Stx1a_604','Stx1a_605','Stx1a_606','Stx1a_607','Stx1a_608','Stx1a_609','Stx1a_61','Stx1a_610','Stx1a_611','Stx1a_612','Stx1a_613','Stx1a_614','Stx1a_615','Stx1a_616','Stx1a_617','Stx1a_618','Stx1a_619','Stx1a_62','Stx1a_620','Stx1a_621','Stx1a_622','Stx1a_623','Stx1a_624','Stx1a_625','Stx1a_626','Stx1a_627','Stx1a_628','Stx1a_629','Stx1a_63','Stx1a_630','Stx1a_631','Stx1a_632','Stx1a_633','Stx1a_634','Stx1a_635','Stx1a_636','Stx1a_637','Stx1a_638','Stx1a_639','Stx1a_64','Stx1a_640','Stx1a_641','Stx1a_642','Stx1a_643','Stx1a_644','Stx1a_645','Stx1a_646','Stx1a_647','Stx1a_648','Stx1a_649','Stx1a_65','Stx1a_650','Stx1a_651','Stx1a_652','Stx1a_653','Stx1a_654','Stx1a_655','Stx1a_656','Stx1a_657','Stx1a_658','Stx1a_659','Stx1a_66','Stx1a_660','Stx1a_661','Stx1a_662','Stx1a_663','Stx1a_664','Stx1a_665','Stx1a_666','Stx1a_667','Stx1a_668','Stx1a_669','Stx1a_67','Stx1a_670','Stx1a_671','Stx1a_68','Stx1a_69','Stx1a_70','Stx1a_705','Stx1a_706','Stx1a_71','Stx1a_72','Stx1a_73','Stx1a_74','Stx1a_75','Stx1a_76','Stx1a_77','Stx1a_78','Stx1a_79','Stx1a_8','Stx1a_80','Stx1a_81','Stx1a_82','Stx1a_83','Stx1a_84','Stx1a_85','Stx1a_86','Stx1a_87','Stx1a_88','Stx1a_89','Stx1a_9','Stx1a_90','Stx1a_91','Stx1a_92','Stx1a_93','Stx1a_94','Stx1a_95','Stx1a_96','Stx1a_97','Stx1a_98','Stx1a_99','Stx1c_12','Stx1c_2','Stx1c_22','Stx1c_222','Stx1c_23','Stx1c_25','Stx1c_26','Stx1c_27','Stx1c_28','Stx1c_3','Stx1c_345','Stx1c_37','Stx1c_405','Stx1c_409','Stx1c_411','Stx1c_412','Stx1c_413','Stx1c_414','Stx1c_415','Stx1c_416','Stx1c_417','Stx1c_418','Stx1c_420','Stx1c_421','Stx1c_422','Stx1c_423','Stx1c_424','Stx1c_425','Stx1c_430',
               'Stx1c_431','Stx1c_432','Stx1c_435','Stx1c_437','Stx1c_438','Stx1c_439','Stx1c_442','Stx1c_443','Stx1c_447','Stx1c_448','Stx1c_471','Stx1c_474','Stx1c_476','Stx1c_478','Stx1c_479','Stx1c_480','Stx1c_481','Stx1c_483','Stx1c_484','Stx1c_485','Stx1c_486','Stx1c_487','Stx1c_488','Stx1c_489','Stx1c_490','Stx1c_491','Stx1c_492','Stx1c_493','Stx1c_494','Stx1c_495','Stx1c_499','Stx1c_500','Stx1c_501','Stx1c_503','Stx1c_504','Stx1c_505','Stx1c_506','Stx1c_507','Stx1c_508','Stx1c_510','Stx1c_511','Stx1c_512','Stx1c_513','Stx1c_519','Stx1c_521','Stx1c_6','Stx1c_60','Stx1c_672','Stx1c_673','Stx1c_674','Stx1c_675','Stx1c_676','Stx1c_677','Stx1c_678','Stx1c_679','Stx1c_680','Stx1c_681','Stx1c_682','Stx1c_683','Stx1c_684','Stx1c_685','Stx1c_686','Stx1c_687','Stx1c_688','Stx1c_689','Stx1c_690','Stx1c_691','Stx1c_692','Stx1c_693','Stx1c_694','Stx1c_695','Stx1c_696','Stx1c_697','Stx1c_698','Stx1c_699','Stx1c_7','Stx1c_700','Stx1c_701','Stx1c_703','Stx1c_704','Stx1c_707','Stx1c_708','Stx1d_34','Stx1d_4','Stx1d_472','Stx1d_475','Stx1d_502','Stx1d_702','Stx1e_13','Stx2a_1','Stx2a_1002','Stx2a_1005','Stx2a_1007','Stx2a_1008','Stx2a_1009','Stx2a_1010','Stx2a_1011','Stx2a_1012','Stx2a_1013','Stx2a_1014','Stx2a_1015','Stx2a_1016','Stx2a_1017','Stx2a_1018','Stx2a_1019','Stx2a_1020','Stx2a_1021','Stx2a_1022','Stx2a_1023','Stx2a_1024','Stx2a_1025','Stx2a_1026','Stx2a_1027','Stx2a_1028','Stx2a_1029','Stx2a_1030','Stx2a_1031','Stx2a_1032','Stx2a_1033','Stx2a_1034','Stx2a_1035','Stx2a_1036','Stx2a_1037','Stx2a_1038','Stx2a_1039','Stx2a_1040','Stx2a_1041','Stx2a_1042','Stx2a_1043','Stx2a_1044','Stx2a_1045','Stx2a_1046','Stx2a_1047','Stx2a_1048','Stx2a_1049','Stx2a_1050','Stx2a_1051','Stx2a_1052','Stx2a_1053','Stx2a_1054','Stx2a_1055','Stx2a_1056','Stx2a_1057','Stx2a_1058','Stx2a_1059','Stx2a_1060','Stx2a_1061','Stx2a_1062','Stx2a_1063','Stx2a_1064','Stx2a_1065','Stx2a_1066','Stx2a_1067','Stx2a_1068','Stx2a_1069','Stx2a_107','Stx2a_1070','Stx2a_1071','Stx2a_1072','Stx2a_1073','Stx2a_1074','Stx2a_1075','Stx2a_1076','Stx2a_1077','Stx2a_1078','Stx2a_1079','Stx2a_1080','Stx2a_1081','Stx2a_1082','Stx2a_1083','Stx2a_1084','Stx2a_1085','Stx2a_1086','Stx2a_1087','Stx2a_1088','Stx2a_1089','Stx2a_1090','Stx2a_1091','Stx2a_1092','Stx2a_1093','Stx2a_1094','Stx2a_1095','Stx2a_1096','Stx2a_1097','Stx2a_1098','Stx2a_1099','Stx2a_11','Stx2a_1100','Stx2a_1101','Stx2a_1102','Stx2a_1103','Stx2a_1104','Stx2a_1105','Stx2a_1106','Stx2a_1107','Stx2a_1108','Stx2a_1109','Stx2a_1110','Stx2a_1111','Stx2a_1112','Stx2a_1113','Stx2a_1114','Stx2a_1115','Stx2a_1116','Stx2a_1117','Stx2a_1118','Stx2a_1119','Stx2a_1120','Stx2a_1121','Stx2a_1122','Stx2a_1123','Stx2a_1124','Stx2a_1125','Stx2a_1126','Stx2a_1127','Stx2a_1128','Stx2a_1130','Stx2a_1131','Stx2a_1132','Stx2a_1133','Stx2a_1134','Stx2a_1135','Stx2a_1136','Stx2a_1137','Stx2a_1138','Stx2a_119','Stx2a_127','Stx2a_128','Stx2a_129','Stx2a_13','Stx2a_1344','Stx2a_1350','Stx2a_139','Stx2a_14','Stx2a_145','Stx2a_149','Stx2a_15','Stx2a_150','Stx2a_153','Stx2a_154','Stx2a_156','Stx2a_158','Stx2a_16','Stx2a_160','Stx2a_162','Stx2a_163','Stx2a_167','Stx2a_169','Stx2a_170','Stx2a_173','Stx2a_174','Stx2a_175','Stx2a_176','Stx2a_18','Stx2a_180','Stx2a_181','Stx2a_182','Stx2a_183','Stx2a_185','Stx2a_19','Stx2a_190','Stx2a_192','Stx2a_197','Stx2a_198','Stx2a_2','Stx2a_200','Stx2a_202','Stx2a_206','Stx2a_207','Stx2a_214','Stx2a_216','Stx2a_219','Stx2a_220','Stx2a_224','Stx2a_227','Stx2a_234','Stx2a_236','Stx2a_243','Stx2a_244','Stx2a_245','Stx2a_250','Stx2a_251','Stx2a_252','Stx2a_253','Stx2a_254','Stx2a_255','Stx2a_257','Stx2a_258','Stx2a_259','Stx2a_260','Stx2a_261','Stx2a_262','Stx2a_264','Stx2a_265','Stx2a_266','Stx2a_267','Stx2a_268','Stx2a_269','Stx2a_270','Stx2a_278','Stx2a_279','Stx2a_280','Stx2a_281','Stx2a_282','Stx2a_287','Stx2a_3','Stx2a_30','Stx2a_300','Stx2a_302','Stx2a_306','Stx2a_315','Stx2a_321','Stx2a_323','Stx2a_328','Stx2a_329','Stx2a_331','Stx2a_332','Stx2a_334','Stx2a_337','Stx2a_338','Stx2a_341','Stx2a_342','Stx2a_343','Stx2a_344','Stx2a_346','Stx2a_348','Stx2a_35','Stx2a_352','Stx2a_353','Stx2a_354','Stx2a_355','Stx2a_356','Stx2a_357','Stx2a_359','Stx2a_361','Stx2a_364','Stx2a_367','Stx2a_368','Stx2a_370','Stx2a_371','Stx2a_372','Stx2a_373','Stx2a_378','Stx2a_379','Stx2a_382','Stx2a_385','Stx2a_386','Stx2a_387','Stx2a_388','Stx2a_391','Stx2a_392','Stx2a_398','Stx2a_4','Stx2a_401','Stx2a_402','Stx2a_403','Stx2a_404','Stx2a_405','Stx2a_407','Stx2a_408','Stx2a_409','Stx2a_412','Stx2a_415','Stx2a_416','Stx2a_417','Stx2a_418','Stx2a_419','Stx2a_421','Stx2a_427','Stx2a_428','Stx2a_429','Stx2a_434','Stx2a_435','Stx2a_436','Stx2a_438','Stx2a_439','Stx2a_440','Stx2a_441','Stx2a_442','Stx2a_443','Stx2a_444','Stx2a_445','Stx2a_446','Stx2a_449','Stx2a_450','Stx2a_451','Stx2a_453','Stx2a_456','Stx2a_458','Stx2a_459','Stx2a_468','Stx2a_469','Stx2a_475','Stx2a_477','Stx2a_479','Stx2a_493','Stx2a_494','Stx2a_495','Stx2a_496','Stx2a_5','Stx2a_512','Stx2a_516','Stx2a_523','Stx2a_525','Stx2a_529','Stx2a_532','Stx2a_535','Stx2a_542','Stx2a_543','Stx2a_548','Stx2a_559','Stx2a_567','Stx2a_578','Stx2a_587','Stx2a_595','Stx2a_6','Stx2a_600','Stx2a_607','Stx2a_608','Stx2a_611','Stx2a_619','Stx2a_629','Stx2a_638','Stx2a_643','Stx2a_644','Stx2a_645','Stx2a_646','Stx2a_648','Stx2a_649','Stx2a_653','Stx2a_654','Stx2a_655','Stx2a_656','Stx2a_657','Stx2a_659','Stx2a_660','Stx2a_661','Stx2a_662','Stx2a_664','Stx2a_666','Stx2a_667','Stx2a_668','Stx2a_669','Stx2a_670','Stx2a_671','Stx2a_672','Stx2a_673','Stx2a_675','Stx2a_676','Stx2a_678','Stx2a_679','Stx2a_683','Stx2a_684','Stx2a_685','Stx2a_686','Stx2a_693','Stx2a_694','Stx2a_695','Stx2a_696','Stx2a_699','Stx2a_715','Stx2a_722','Stx2a_723','Stx2a_728','Stx2a_729','Stx2a_730','Stx2a_731','Stx2a_732','Stx2a_733','Stx2a_734','Stx2a_735','Stx2a_745','Stx2a_747','Stx2a_748','Stx2a_751','Stx2a_753','Stx2a_759','Stx2a_760','Stx2a_764','Stx2a_766','Stx2a_767','Stx2a_768','Stx2a_769','Stx2a_77','Stx2a_770','Stx2a_771','Stx2a_773','Stx2a_777','Stx2a_78','Stx2a_781','Stx2a_783','Stx2a_785','Stx2a_788','Stx2a_789','Stx2a_790','Stx2a_791','Stx2a_793','Stx2a_795','Stx2a_797','Stx2a_798','Stx2a_800','Stx2a_801','Stx2a_802','Stx2a_804','Stx2a_806','Stx2a_81','Stx2a_810','Stx2a_815','Stx2a_817','Stx2a_820','Stx2a_821','Stx2a_824','Stx2a_826','Stx2a_83','Stx2a_834','Stx2a_836','Stx2a_838','Stx2a_84','Stx2a_840','Stx2a_845','Stx2a_846','Stx2a_847','Stx2a_848','Stx2a_853','Stx2a_854','Stx2a_855','Stx2a_857','Stx2a_858','Stx2a_862','Stx2a_865','Stx2a_868','Stx2a_875','Stx2a_878','Stx2a_885','Stx2a_886','Stx2a_888','Stx2a_891','Stx2a_902','Stx2a_906','Stx2a_909','Stx2a_910','Stx2a_912','Stx2a_913','Stx2a_918','Stx2a_921','Stx2a_923','Stx2a_925','Stx2a_929','Stx2a_930','Stx2a_931','Stx2a_933','Stx2a_935','Stx2a_939','Stx2a_945','Stx2a_950','Stx2a_955','Stx2a_956','Stx2a_960','Stx2a_962','Stx2a_968','Stx2a_980','Stx2a_983','Stx2a_996','Stx2acd_304','Stx2a-Stx2f_chimera_621','Stx2b_101','Stx2b_105','Stx2b_109','Stx2b_110','Stx2b_111','Stx2b_113','Stx2b_1139','Stx2b_114','Stx2b_1140','Stx2b_1141','Stx2b_1142','Stx2b_1143','Stx2b_1144','Stx2b_1145','Stx2b_1146','Stx2b_1147','Stx2b_1148','Stx2b_1149','Stx2b_1150','Stx2b_1151','Stx2b_1152','Stx2b_1153','Stx2b_1154','Stx2b_1155','Stx2b_1156','Stx2b_1157','Stx2b_1158','Stx2b_1159','Stx2b_116','Stx2b_1160','Stx2b_1161','Stx2b_1162','Stx2b_1163','Stx2b_1164','Stx2b_1165','Stx2b_1166','Stx2b_1167','Stx2b_1168','Stx2b_1169','Stx2b_117','Stx2b_1170','Stx2b_1171','Stx2b_1172','Stx2b_1173','Stx2b_1174','Stx2b_1175','Stx2b_1176','Stx2b_1177','Stx2b_1178','Stx2b_1179','Stx2b_118','Stx2b_1180','Stx2b_1181','Stx2b_1182','Stx2b_1183','Stx2b_1184','Stx2b_1185','Stx2b_1186','Stx2b_1187','Stx2b_1188','Stx2b_1189','Stx2b_1190','Stx2b_1191','Stx2b_1192','Stx2b_1193','Stx2b_1194','Stx2b_1195','Stx2b_1196','Stx2b_1197','Stx2b_1198','Stx2b_1199','Stx2b_120','Stx2b_1200','Stx2b_1201','Stx2b_1202','Stx2b_1203','Stx2b_1204','Stx2b_1205','Stx2b_1206','Stx2b_1207','Stx2b_1208','Stx2b_1209','Stx2b_121','Stx2b_122','Stx2b_135','Stx2b_138','Stx2b_186','Stx2b_194','Stx2b_209','Stx2b_215','Stx2b_221','Stx2b_23','Stx2b_233','Stx2b_239','Stx2b_24','Stx2b_247','Stx2b_28','Stx2b_29','Stx2b_305','Stx2b_307','Stx2b_308','Stx2b_311','Stx2b_317','Stx2b_319','Stx2b_324','Stx2b_325','Stx2b_336','Stx2b_347','Stx2b_394','Stx2b_447','Stx2b_448','Stx2b_45','Stx2b_452','Stx2b_46','Stx2b_460','Stx2b_461','Stx2b_473','Stx2b_488','Stx2b_489','Stx2b_491','Stx2b_507','Stx2b_508','Stx2b_518','Stx2b_521','Stx2b_531','Stx2b_54','Stx2b_540','Stx2b_541','Stx2b_546','Stx2b_549','Stx2b_55','Stx2b_550','Stx2b_56','Stx2b_563','Stx2b_57','Stx2b_576','Stx2b_577','Stx2b_582','Stx2b_589','Stx2b_59','Stx2b_591','Stx2b_599','Stx2b_60','Stx2b_601','Stx2b_609','Stx2b_61','Stx2b_614','Stx2b_615','Stx2b_616','Stx2b_617','Stx2b_620','Stx2b_622','Stx2b_628','Stx2b_632','Stx2b_634','Stx2b_639','Stx2b_640','Stx2b_650','Stx2b_651','Stx2b_652','Stx2b_674','Stx2b_738','Stx2b_739','Stx2b_744','Stx2b_749','Stx2b_752','Stx2b_754','Stx2b_758','Stx2b_761','Stx2b_762','Stx2b_763','Stx2b_779','Stx2b_780','Stx2b_807','Stx2b_830','Stx2b_831','Stx2b_849','Stx2b_859','Stx2b_864','Stx2b_874','Stx2b_876','Stx2b_877','Stx2b_88','Stx2b_889','Stx2b_892','Stx2b_893','Stx2b_894','Stx2b_895','Stx2b_897','Stx2b_899','Stx2b_900','Stx2b_901','Stx2b_904','Stx2b_907','Stx2b_908','Stx2b_911','Stx2b_915','Stx2b_916','Stx2b_917','Stx2b_924','Stx2b_927','Stx2b_928','Stx2b_934',
               'Stx2b_36','Stx2b_957','Stx2b_958','Stx2b_964','Stx2b_969','Stx2b_973','Stx2b_975','Stx2b_976','Stx2b_977','Stx2b_985','Stx2b_997','Stx2b_998','Stx2b_999','Stx2c_1000','Stx2c_1001','Stx2c_1003','Stx2c_1004','Stx2c_1006','Stx2c_106','Stx2c_1210','Stx2c_1211','Stx2c_1212','Stx2c_1213','Stx2c_1214','Stx2c_1215','Stx2c_1216','Stx2c_1217','Stx2c_1218','Stx2c_1219','Stx2c_1220','Stx2c_1221','Stx2c_1222','Stx2c_1223','Stx2c_1224','Stx2c_1225','Stx2c_1226','Stx2c_1227','Stx2c_1228','Stx2c_1229','Stx2c_1230','Stx2c_1231','Stx2c_1232','Stx2c_1233','Stx2c_1234','Stx2c_1235','Stx2c_1236','Stx2c_1237','Stx2c_1238','Stx2c_1239','Stx2c_1240','Stx2c_1241','Stx2c_1242','Stx2c_1243','Stx2c_1244','Stx2c_1245','Stx2c_1246','Stx2c_1247','Stx2c_1248','Stx2c_1249','Stx2c_1250','Stx2c_1251','Stx2c_1252','Stx2c_1253','Stx2c_1254','Stx2c_1255','Stx2c_1256','Stx2c_1257','Stx2c_1258','Stx2c_1259','Stx2c_1260','Stx2c_1261','Stx2c_1262','Stx2c_1263','Stx2c_130','Stx2c_131','Stx2c_143','Stx2c_148','Stx2c_152','Stx2c_155','Stx2c_157','Stx2c_159','Stx2c_161','Stx2c_165','Stx2c_166','Stx2c_17','Stx2c_171','Stx2c_172','Stx2c_177','Stx2c_178','Stx2c_179','Stx2c_184','Stx2c_187','Stx2c_188','Stx2c_189','Stx2c_199','Stx2c_20','Stx2c_201','Stx2c_205','Stx2c_210','Stx2c_212','Stx2c_22','Stx2c_222','Stx2c_226','Stx2c_228','Stx2c_229','Stx2c_231','Stx2c_241','Stx2c_242','Stx2c_263','Stx2c_284','Stx2c_286','Stx2c_288','Stx2c_289','Stx2c_290','Stx2c_291','Stx2c_292','Stx2c_293','Stx2c_294','Stx2c_295','Stx2c_296','Stx2c_297','Stx2c_312','Stx2c_313','Stx2c_314','Stx2c_316','Stx2c_320','Stx2c_322','Stx2c_326','Stx2c_327','Stx2c_330','Stx2c_333','Stx2c_335','Stx2c_339','Stx2c_340','Stx2c_345','Stx2c_349','Stx2c_351','Stx2c_360','Stx2c_362','Stx2c_363','Stx2c_365','Stx2c_366','Stx2c_37','Stx2c_374','Stx2c_375','Stx2c_377','Stx2c_380','Stx2c_381','Stx2c_383','Stx2c_384','Stx2c_389','Stx2c_390','Stx2c_395','Stx2c_399','Stx2c_400','Stx2c_406','Stx2c_410','Stx2c_411','Stx2c_420','Stx2c_422','Stx2c_426','Stx2c_433','Stx2c_454','Stx2c_457','Stx2c_476','Stx2c_485','Stx2c_501','Stx2c_505','Stx2c_506','Stx2c_517','Stx2c_522','Stx2c_527','Stx2c_534','Stx2c_537','Stx2c_565','Stx2c_569','Stx2c_581','Stx2c_606','Stx2c_642','Stx2c_658','Stx2c_67','Stx2c_680','Stx2c_681','Stx2c_687','Stx2c_688','Stx2c_689','Stx2c_690','Stx2c_691','Stx2c_697','Stx2c_7','Stx2c_70','Stx2c_702','Stx2c_703','Stx2c_704','Stx2c_707','Stx2c_708','Stx2c_709','Stx2c_71','Stx2c_710','Stx2c_714','Stx2c_724','Stx2c_727','Stx2c_737','Stx2c_756','Stx2c_757','Stx2c_765','Stx2c_772','Stx2c_775','Stx2c_778','Stx2c_787','Stx2c_792','Stx2c_796','Stx2c_799','Stx2c_8','Stx2c_803','Stx2c_805','Stx2c_808','Stx2c_812','Stx2c_816','Stx2c_818','Stx2c_819','Stx2c_822','Stx2c_825','Stx2c_827','Stx2c_829','Stx2c_835','Stx2c_839','Stx2c_841','Stx2c_842','Stx2c_844','Stx2c_850','Stx2c_852','Stx2c_86','Stx2c_866','Stx2c_869','Stx2c_870','Stx2c_871','Stx2c_872','Stx2c_873','Stx2c_880','Stx2c_881','Stx2c_890','Stx2c_896','Stx2c_903','Stx2c_914','Stx2c_919','Stx2c_92','Stx2c_922','Stx2c_926','Stx2c_93','Stx2c_94','Stx2c_95','Stx2c_96','Stx2c_961','Stx2c_963','Stx2c_97','Stx2c_981','Stx2c_993','Stx2c_994','Stx2c_995','Stx2d_10','Stx2d_100','Stx2d_112','Stx2d_115','Stx2d_12','Stx2d_1264','Stx2d_1265','Stx2d_1266','Stx2d_1267','Stx2d_1268','Stx2d_1269','Stx2d_1270','Stx2d_1271','Stx2d_1272','Stx2d_1273','Stx2d_1274','Stx2d_1275','Stx2d_1276','Stx2d_1277','Stx2d_1278','Stx2d_1279','Stx2d_1280','Stx2d_1281','Stx2d_1282','Stx2d_1283','Stx2d_1284','Stx2d_1285','Stx2d_1286','Stx2d_1287','Stx2d_1288','Stx2d_1289','Stx2d_132','Stx2d_134','Stx2d_137','Stx2d_144','Stx2d_151','Stx2d_164','Stx2d_168','Stx2d_191','Stx2d_195','Stx2d_196','Stx2d_203','Stx2d_204','Stx2d_208','Stx2d_213','Stx2d_230','Stx2d_232','Stx2d_246','Stx2d_27','Stx2d_272','Stx2d_274','Stx2d_275','Stx2d_276','Stx2d_277','Stx2d_309','Stx2d_318','Stx2d_32','Stx2d_33','Stx2d_350','Stx2d_358','Stx2d_369','Stx2d_376','Stx2d_38','Stx2d_393','Stx2d_396','Stx2d_397','Stx2d_413','Stx2d_423','Stx2d_424','Stx2d_425','Stx2d_430','Stx2d_431','Stx2d_432','Stx2d_437','Stx2d_455','Stx2d_462','Stx2d_471','Stx2d_483','Stx2d_484','Stx2d_492','Stx2d_497','Stx2d_500','Stx2d_51','Stx2d_514','Stx2d_536','Stx2d_539','Stx2d_570','Stx2d_594','Stx2d_631','Stx2d_647','Stx2d_663','Stx2d_665','Stx2d_677','Stx2d_68','Stx2d_682','Stx2d_69','Stx2d_698','Stx2d_700','Stx2d_701','Stx2d_711','Stx2d_73','Stx2d_74','Stx2d_740','Stx2d_741','Stx2d_742','Stx2d_743','Stx2d_746','Stx2d_75','Stx2d_750','Stx2d_755','Stx2d_774','Stx2d_79','Stx2d_794','Stx2d_811','Stx2d_813','Stx2d_814','Stx2d_832','Stx2d_833','Stx2d_843','Stx2d_860','Stx2d_861','Stx2d_863','Stx2d_879','Stx2d_882','Stx2d_887','Stx2d_9','Stx2d_905','Stx2d_920','Stx2d_932','Stx2d_937','Stx2d_949','Stx2d_954','Stx2d_959','Stx2d_970','Stx2d_971','Stx2d_972','Stx2d_98','Stx2d_99','Stx2e_102','Stx2e_1290','Stx2e_1291','Stx2e_1292','Stx2e_1293','Stx2e_1294','Stx2e_1295','Stx2e_1296','Stx2e_1297','Stx2e_1298','Stx2e_1299','Stx2e_1300','Stx2e_1301','Stx2e_1302','Stx2e_133','Stx2e_1353','Stx2e_136','Stx2e_146','Stx2e_217','Stx2e_25','Stx2e_31','Stx2e_34','Stx2e_36','Stx2e_47','Stx2e_498','Stx2e_52','Stx2e_556','Stx2e_58','Stx2e_580','Stx2e_583','Stx2e_592','Stx2e_593','Stx2e_610','Stx2e_613','Stx2e_62','Stx2e_624','Stx2e_626','Stx2e_63','Stx2e_64','Stx2e_76','Stx2e_784','Stx2e_80','Stx2e_82','Stx2e_85','Stx2e_883','Stx2e_884','Stx2e_898','Stx2e_91','Stx2e_940','Stx2e_941','Stx2e_942','Stx2e_943','Stx2e_946','Stx2e_948','Stx2e_952','Stx2e_953','Stx2e_987','Stx2e_988','Stx2f_1303','Stx2f_1304','Stx2f_1305','Stx2f_1306','Stx2f_1307','Stx2f_1308','Stx2f_1309','Stx2f_1310','Stx2f_1311','Stx2f_1312','Stx2f_1313','Stx2f_1342','Stx2f_1343','Stx2f_1346','Stx2f_1347','Stx2f_1348','Stx2f_1349','Stx2f_141','Stx2f_142','Stx2f_65','Stx2f_725','Stx2f_726','Stx2f_782','Stx2f_837','Stx2f_89','Stx2f_90','Stx2f_965','Stx2f_966','Stx2f_967','Stx2f_974','Stx2f_984','Stx2f_986','Stx2g_1314','Stx2g_1315','Stx2g_1316','Stx2g_1317','Stx2g_1318','Stx2g_1319','Stx2g_1320','Stx2g_1321','Stx2g_1322','Stx2g_147','Stx2g_193','Stx2g_211','Stx2g_26','Stx2g_39','Stx2g_42','Stx2g_502','Stx2g_510','Stx2g_511','Stx2g_66','Stx2g_717','Stx2g_951','Stx2g_978','Stx2h_49','Stx2i_235','Stx2i_43','Stx2i_53','Stx2j_103','Stx2j_104','Stx2j_108','Stx2j_1323','Stx2j_1324','Stx2j_1325','Stx2j_1326','Stx2j_1327','Stx2j_1328','Stx2j_1329','Stx2j_1330','Stx2j_1331','Stx2j_1332','Stx2j_1333','Stx2j_1334','Stx2j_1335','Stx2j_1336','Stx2j_1337','Stx2j_1338','Stx2j_1339','Stx2j_218','Stx2j_223','Stx2j_225','Stx2j_237','Stx2j_240','Stx2j_692','Stx2j_705','Stx2j_706','Stx2j_989','Stx2j_990','Stx2j_991','Stx2j_992','Stx2k_1340','Stx2k_1351','Stx2k_40','Stx2k_464','Stx2k_50','Stx2k_519','Stx2k_721','Stx2k_944','Stx2k_947','Stx2k_979','Stx2l_1341','Stx2l_1345','Stx2l_21','Stx2l_465','Stx2l_466','Stx2l_72','Stx2l_720','Stx2l_823','Stx2l_856','Stx2l_938','Stx2m_48','Stx2m_547','Stx2n_126','Stx2o_1352','Stx2o_41','Stx2o_545','Stx2m_712','Stx2m_713']


generalist = ['{}'.format(args.genus)]

                    
#format is file, columname, value to count, column2name, value to count
def count_rows_with_genus_and_allele(csv_file, col1_name, genus, col2_name, allele):
    # Load the CSV file
    df = pandas.read_csv(csv_file)
    
    # Ensure columns are treated as strings
    df[col1_name] = df[col1_name].astype(str)
    df[col2_name] = df[col2_name].astype(str)

    # --- Criteria 2: Source - Standard Substring/Word Check ---
    # Create a boolean mask for the second target value in the second column
    # For a simple word check, you can use .str.contains() without complex regex if partial matches are fine
    # If target2 also needs exact word boundary matching, use a similar regex pattern as target1
    mask1 = df[col1_name].str.contains(re.escape(genus), regex=True, flags=re.IGNORECASE)
    
    # --- Criteria 2: Allele - Exact Match using Regex Word Boundaries ---
    # Create a boolean mask for the exact match requirement (e.g., 'a_1' only, not 'a_10')
    pattern2 = r'\b' + re.escape(allele) + r'\b'
    # .str.contains() returns True if the pattern is found anywhere in the cell
    mask2 = df[col2_name].str.contains(pattern2, regex=True, flags=re.IGNORECASE)
    

    # --- Combine Criteria ---
    # Use the logical AND operator (&) to find rows that satisfy both masks
    combined_mask = mask1 & mask2
    
    # Sum the boolean mask (True counts as 1, False counts as 0) to get the final row count
    total_matching_rows = combined_mask.sum()
    
    return int(total_matching_rows)

def count_rows_with_genus_allele_and_source(csv_file, col1_name, genus, col2_name, allele, col3_name, source):
    # Load the CSV file
    df = pandas.read_csv(csv_file)
    
    # Ensure columns are treated as strings
    df[col1_name] = df[col1_name].astype(str)
    df[col2_name] = df[col2_name].astype(str)
    df[col3_name] = df[col3_name].astype(str)

    # --- Criteria 1: Genus - Standard Substring/Word Check ---
    # Create a boolean mask for the second target value in the second column
    # For a simple word check, you can use .str.contains() without complex regex if partial matches are fine
    # If target1 also needs exact word boundary matching, use a similar regex pattern as target1
    mask1 = df[col1_name].str.contains(re.escape(genus), regex=True, flags=re.IGNORECASE)
    
    # --- Criteria 2: Allele - Exact Match using Regex Word Boundaries ---
    # Create a boolean mask for the exact match requirement (e.g., 'a_1' only, not 'a_10')
    pattern2 = r'\b' + re.escape(allele) + r'\b'
    # .str.contains() returns True if the pattern is found anywhere in the cell
    mask2 = df[col2_name].str.contains(pattern2, regex=True, flags=re.IGNORECASE)
    
    # --- Criteria 3: Source - Standard Substring/Word Check ---
    # Create a boolean mask for the second target value in the second column
    # For a simple word check, you can use .str.contains() without complex regex if partial matches are fine
    # If target3 also needs exact word boundary matching, use a similar regex pattern as target1
    mask3 = df[col3_name].str.contains(re.escape(source), regex=True, flags=re.IGNORECASE)

    # --- Combine Criteria ---
    # Use the logical AND operator (&) to find rows that satisfy both masks
    combined_mask = mask1 & mask2 & mask3
    
    # Sum the boolean mask (True counts as 1, False counts as 0) to get the final row count
    total_matching_rows = combined_mask.sum()
    
    return int(total_matching_rows)


#read in the database file that contains sources
#inputdata = pandas.read_csv(args.infile)
csv_file_path = "{}".format(args.infile)

#output file for Stx profiles
profilesfile = 'VTEC_stx_profiles_counts_260420.csv'

with open(profilesfile, 'w') as file:
    csv_file = csv.writer(file, delimiter=',')
    with open(profilesfile, 'a+') as file:
        file.write("Genus,Total_w_StxProfile,Stx_profile,Source,total_from_source_with_profile\n")
    for genus in generalist:
        for stxprofile in profileslist:
           
            #count rows matching only the genus and stx profile
            counttotal = count_rows_with_genus_and_allele(csv_file_path,'scientific_name',genus,'Concatenated_profile', stxprofile)
            
            for source in sourcelist:
                # Count rows matching both criteria
                countsource = count_rows_with_genus_allele_and_source(csv_file_path, 'scientific_name', genus,'Concatenated_profile', stxprofile, 'source_type', source)
                    
                with open(profilesfile, 'a+') as file:
                    file.write("{g},{t},{h},{s},{countt}\n".format(g=genus, t=counttotal, h=stxprofile,s=source,
                                                                                countt=countsource))
print("Finished counting Stx profiles, file output is VTEC_stx_profiles_counts_260420.csv")
print("Now counting individual alleles. This might take a while.")

#output file for Stx alleles
allelesfile = 'VTEC_stx_alleles_counts__260420.csv'
with open(allelesfile, 'w') as file:
    csv_file = csv.writer(file, delimiter=',')
    with open(allelesfile, 'a+') as file:
        file.write("Genus,Stx_allele,Total_w_StxAllele,Source,total_from_source_with_allele\n")
        for genus in generalist:
            for stxallele in alleleslist:
                #target_col1 = "{a}".format(a=stxallele)
                print("Counting Stx allele profiles for: ", stxallele)
                
                #count rows matching only the allele
                counttotal = count_rows_with_genus_and_allele(csv_file_path,'scientific_name',genus,'Concatenated_alleles', stxallele)
                
                for source in sourcelist:
                    # Count rows matching all three criteria
                    countallelesource = count_rows_with_genus_allele_and_source(csv_file_path, 'scientific_name', genus,'Concatenated_alleles', stxallele, 'source_type', source)
                    
                    with open(allelesfile, 'a+') as file:
                        file.write("{g},{c},{t},{s},{countt}\n".format(g=genus, c=stxallele, t=counttotal, s=source, countt=countallelesource))

print("Finished counting Stx alleles, file output is VTEC_stx_alleles_counts_260420.csv")
