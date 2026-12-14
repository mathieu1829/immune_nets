import pandas as pd

from immune_nets.entities import ImmuneRepertoire
from immune_nets.creation.algorithms.common_methods import split_tcr_column

class ImmuneRepertoireFactory:

    @staticmethod
    def from_10x_csv(path, name, desc) -> ImmuneRepertoire:
        df =  pd.read_csv(path)
        if "tcrb_aa" not in df.columns:
            df['tcra_aa'] = df['cdr3s_aa'].apply(lambda x: split_tcr_column(x, subunit="TRA"))
            df['tcrb_aa'] = df['cdr3s_aa'].apply(lambda x: split_tcr_column(x, subunit="TRB"))
        new_repertoire = ImmuneRepertoire(name=name, description=desc, clones=df)
        return new_repertoire

    @classmethod
    def fromCSVTest(cls,path) -> ImmuneRepertoire:
        return cls.from_10x_csv(path=path, name="test repertoire", desc=" ")
