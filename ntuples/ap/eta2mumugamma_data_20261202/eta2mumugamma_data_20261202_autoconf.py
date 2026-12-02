from Configurables import DaVinci, CondDB
DaVinci().DataType = '2018'
DaVinci().InputType = 'MDST'
DaVinci().Simulation = False
DaVinci().Lumi = False
DaVinci().Turbo = True
CondDB(LatestGlobalTagByDataType='2018')
