# -*- coding: utf-8 -*-
"""
Script containing OnebpaProtein generator test case.

:Authors:
    Mark Driver <mdd31>
"""

import logging
import unittest
import pathlib
import networkx as nx
import bpmsimulator.generators.onebpaproteingenerator as onebpagen
from bpmsimulator.classes.molecule.onebpaprotein import OnebpaProtein
from bpmsimulator.classes.molecule.onebpacationpiprotein import OneBPACationPiProtein
from bpmsimulator.classes.monomer.onebpamonomer import OnebpaMonomer
from bpmsimulator.classes.potential.uniformharmonicbondpotential import UniformHarmonicBondPotential
from bpmsimulator.classes.potential.onebpa.onebpaanglepotential import OnebpaAnglePotential
from bpmsimulator.classes.potential.onebpa.onebpadihedraltabpotential import OnebpaDihedralPotential
from bpmsimulator.classes.potential.onebpa.onebpacoulombpotential import OnebpaCoulombPotential
from bpmsimulator.classes.potential.onebpa.onebpadispersionpotential import OnebpaDispersionPotential
from bpmsimulator.classes.potential.onebpa.onebpacationpitpotential import OnebpaCationPiPotential
import bpmsimulator.information.onebpadata as onebpadata

logging.basicConfig()
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.INFO)

class OneBpaProteinGeneratorTestCase(unittest.TestCase):
    """OneBpaProteinGenerator Test Case."""

    def setUp(self):
        """Set up before tests.

        Returns
        -------
        None.

        """
        self.maxDiff = None
        parent_directory = pathlib.Path(__file__).parents[1]
        self.example_file = (parent_directory / "resources/Nup49_lowcharge.txt").absolute().as_posix()
        self.expected_pdb_contents = """ATOM      1  M   MET     1       0.000   0.000   0.000  1.00  0.00
ATOM      2  F   PHE     2       3.800   0.000   0.000  1.00  0.00
ATOM      3  G   GLY     3       5.700   3.291   0.000  1.00  0.00
ATOM      4  L   LEU     4       3.800   6.582   0.000  1.00  0.00
ATOM      5  N   ASN     5       0.000   6.582   0.000  1.00  0.00
ATOM      6  K   LYS     6      -1.900   3.291   0.000  1.00  0.00
ATOM      7  A   ALA     7       0.000   0.000   5.000  1.00  0.00
ATOM      8  S   SER     8       3.800   0.000   5.000  1.00  0.00
ATOM      9  S   SER     9       5.700   3.291   5.000  1.00  0.00
ATOM     10  T   THR    10       3.800   6.582   5.000  1.00  0.00
ATOM     11  P   PRO    11       0.000   6.582   5.000  1.00  0.00
ATOM     12  A   ALA    12      -1.900   3.291   5.000  1.00  0.00
ATOM     13  G   GLY    13       0.000   0.000  10.000  1.00  0.00
ATOM     14  G   GLY    14       3.800   0.000  10.000  1.00  0.00
ATOM     15  L   LEU    15       5.700   3.291  10.000  1.00  0.00
ATOM     16  F   PHE    16       3.800   6.582  10.000  1.00  0.00
ATOM     17  G   GLY    17       0.000   6.582  10.000  1.00  0.00
ATOM     18  Q   GLN    18      -1.900   3.291  10.000  1.00  0.00
ATOM     19  A   ALA    19       0.000   0.000  15.000  1.00  0.00
ATOM     20  S   SER    20       3.800   0.000  15.000  1.00  0.00
ATOM     21  G   GLY    21       5.700   3.291  15.000  1.00  0.00
ATOM     22  A   ALA    22       3.800   6.582  15.000  1.00  0.00
ATOM     23  S   SER    23       0.000   6.582  15.000  1.00  0.00
ATOM     24  T   THR    24      -1.900   3.291  15.000  1.00  0.00
ATOM     25  G   GLY    25       0.000   0.000  20.000  1.00  0.00
ATOM     26  N   ASN    26       3.800   0.000  20.000  1.00  0.00
ATOM     27  A   ALA    27       5.700   3.291  20.000  1.00  0.00
ATOM     28  N   ASN    28       3.800   6.582  20.000  1.00  0.00
ATOM     29  T   THR    29       0.000   6.582  20.000  1.00  0.00
ATOM     30  G   GLY    30      -1.900   3.291  20.000  1.00  0.00
ATOM     31  F   PHE    31       0.000   0.000  25.000  1.00  0.00
ATOM     32  S   SER    32       3.800   0.000  25.000  1.00  0.00
ATOM     33  F   PHE    33       5.700   3.291  25.000  1.00  0.00
ATOM     34  G   GLY    34       3.800   6.582  25.000  1.00  0.00
ATOM     35  G   GLY    35       0.000   6.582  25.000  1.00  0.00
ATOM     36  T   THR    36      -1.900   3.291  25.000  1.00  0.00
ATOM     37  Q   GLN    37       0.000   0.000  30.000  1.00  0.00
ATOM     38  T   THR    38       3.800   0.000  30.000  1.00  0.00
ATOM     39  G   GLY    39       5.700   3.291  30.000  1.00  0.00
ATOM     40  Q   GLN    40       3.800   6.582  30.000  1.00  0.00
ATOM     41  N   ASN    41       0.000   6.582  30.000  1.00  0.00
ATOM     42  T   THR    42      -1.900   3.291  30.000  1.00  0.00
ATOM     43  G   GLY    43       0.000   0.000  35.000  1.00  0.00
ATOM     44  P   PRO    44       3.800   0.000  35.000  1.00  0.00
ATOM     45  S   SER    45       5.700   3.291  35.000  1.00  0.00
ATOM     46  T   THR    46       3.800   6.582  35.000  1.00  0.00
ATOM     47  G   GLY    47       0.000   6.582  35.000  1.00  0.00
ATOM     48  G   GLY    48      -1.900   3.291  35.000  1.00  0.00
ATOM     49  L   LEU    49       0.000   0.000  40.000  1.00  0.00
ATOM     50  F   PHE    50       3.800   0.000  40.000  1.00  0.00
ATOM     51  G   GLY    51       5.700   3.291  40.000  1.00  0.00
ATOM     52  A   ALA    52       3.800   6.582  40.000  1.00  0.00
ATOM     53  K   LYS    53       0.000   6.582  40.000  1.00  0.00
ATOM     54  P   PRO    54      -1.900   3.291  40.000  1.00  0.00
ATOM     55  A   ALA    55       0.000   0.000  45.000  1.00  0.00
ATOM     56  G   GLY    56       3.800   0.000  45.000  1.00  0.00
ATOM     57  S   SER    57       5.700   3.291  45.000  1.00  0.00
ATOM     58  T   THR    58       3.800   6.582  45.000  1.00  0.00
ATOM     59  G   GLY    59       0.000   6.582  45.000  1.00  0.00
ATOM     60  G   GLY    60      -1.900   3.291  45.000  1.00  0.00
ATOM     61  L   LEU    61       0.000   0.000  50.000  1.00  0.00
ATOM     62  G   GLY    62       3.800   0.000  50.000  1.00  0.00
ATOM     63  A   ALA    63       5.700   3.291  50.000  1.00  0.00
ATOM     64  S   SER    64       3.800   6.582  50.000  1.00  0.00
ATOM     65  F   PHE    65       0.000   6.582  50.000  1.00  0.00
ATOM     66  G   GLY    66      -1.900   3.291  50.000  1.00  0.00
ATOM     67  Q   GLN    67       0.000   0.000  55.000  1.00  0.00
ATOM     68  Q   GLN    68       3.800   0.000  55.000  1.00  0.00
ATOM     69  Q   GLN    69       5.700   3.291  55.000  1.00  0.00
ATOM     70  Q   GLN    70       3.800   6.582  55.000  1.00  0.00
ATOM     71  Q   GLN    71       0.000   6.582  55.000  1.00  0.00
ATOM     72  S   SER    72      -1.900   3.291  55.000  1.00  0.00
ATOM     73  Q   GLN    73       0.000   0.000  60.000  1.00  0.00
ATOM     74  T   THR    74       3.800   0.000  60.000  1.00  0.00
ATOM     75  N   ASN    75       5.700   3.291  60.000  1.00  0.00
ATOM     76  A   ALA    76       3.800   6.582  60.000  1.00  0.00
ATOM     77  F   PHE    77       0.000   6.582  60.000  1.00  0.00
ATOM     78  G   GLY    78      -1.900   3.291  60.000  1.00  0.00
ATOM     79  G   GLY    79       0.000   0.000  65.000  1.00  0.00
ATOM     80  S   SER    80       3.800   0.000  65.000  1.00  0.00
ATOM     81  A   ALA    81       5.700   3.291  65.000  1.00  0.00
ATOM     82  T   THR    82       3.800   6.582  65.000  1.00  0.00
ATOM     83  T   THR    83       0.000   6.582  65.000  1.00  0.00
ATOM     84  G   GLY    84      -1.900   3.291  65.000  1.00  0.00
ATOM     85  G   GLY    85       0.000   0.000  70.000  1.00  0.00
ATOM     86  G   GLY    86       3.800   0.000  70.000  1.00  0.00
ATOM     87  L   LEU    87       5.700   3.291  70.000  1.00  0.00
ATOM     88  F   PHE    88       3.800   6.582  70.000  1.00  0.00
ATOM     89  G   GLY    89       0.000   6.582  70.000  1.00  0.00
ATOM     90  N   ASN    90      -1.900   3.291  70.000  1.00  0.00
ATOM     91  K   LYS    91       0.000   0.000  75.000  1.00  0.00
ATOM     92  P   PRO    92       3.800   0.000  75.000  1.00  0.00
ATOM     93  N   ASN    93       5.700   3.291  75.000  1.00  0.00
ATOM     94  N   ASN    94       3.800   6.582  75.000  1.00  0.00
ATOM     95  T   THR    95       0.000   6.582  75.000  1.00  0.00
ATOM     96  A   ALA    96      -1.900   3.291  75.000  1.00  0.00
ATOM     97  N   ASN    97       0.000   0.000  80.000  1.00  0.00
ATOM     98  T   THR    98       3.800   0.000  80.000  1.00  0.00
ATOM     99  G   GLY    99       5.700   3.291  80.000  1.00  0.00
ATOM    100  G   GLY   100       3.800   6.582  80.000  1.00  0.00
ATOM    101  G   GLY   101       0.000   6.582  80.000  1.00  0.00
ATOM    102  L   LEU   102      -1.900   3.291  80.000  1.00  0.00
ATOM    103  F   PHE   103       0.000   0.000  85.000  1.00  0.00
ATOM    104  G   GLY   104       3.800   0.000  85.000  1.00  0.00
ATOM    105  A   ALA   105       5.700   3.291  85.000  1.00  0.00
ATOM    106  N   ASN   106       3.800   6.582  85.000  1.00  0.00
ATOM    107  S   SER   107       0.000   6.582  85.000  1.00  0.00
ATOM    108  N   ASN   108      -1.900   3.291  85.000  1.00  0.00
ATOM    109  S   SER   109       0.000   0.000  90.000  1.00  0.00
ATOM    110  N   ASN   110       3.800   0.000  90.000  1.00  0.00
ATOM    111  S   SER   111       5.700   3.291  90.000  1.00  0.00
ATOM    112  G   GLY   112       3.800   6.582  90.000  1.00  0.00
ATOM    113  S   SER   113       0.000   6.582  90.000  1.00  0.00
ATOM    114  L   LEU   114      -1.900   3.291  90.000  1.00  0.00
ATOM    115  F   PHE   115       0.000   0.000  95.000  1.00  0.00
ATOM    116  G   GLY   116       3.800   0.000  95.000  1.00  0.00
ATOM    117  S   SER   117       5.700   3.291  95.000  1.00  0.00
ATOM    118  N   ASN   118       3.800   6.582  95.000  1.00  0.00
ATOM    119  N   ASN   119       0.000   6.582  95.000  1.00  0.00
ATOM    120  A   ALA   120      -1.900   3.291  95.000  1.00  0.00
ATOM    121  Q   GLN   121       0.000   0.000 100.000  1.00  0.00
ATOM    122  T   THR   122       3.800   0.000 100.000  1.00  0.00
ATOM    123  S   SER   123       5.700   3.291 100.000  1.00  0.00
ATOM    124  R   ARG   124       3.800   6.582 100.000  1.00  0.00
ATOM    125  G   GLY   125       0.000   6.582 100.000  1.00  0.00
ATOM    126  L   LEU   126      -1.900   3.291 100.000  1.00  0.00
ATOM    127  F   PHE   127       0.000   0.000 105.000  1.00  0.00
ATOM    128  G   GLY   128       3.800   0.000 105.000  1.00  0.00
ATOM    129  N   ASN   129       5.700   3.291 105.000  1.00  0.00
ATOM    130  N   ASN   130       3.800   6.582 105.000  1.00  0.00
ATOM    131  N   ASN   131       0.000   6.582 105.000  1.00  0.00
ATOM    132  T   THR   132      -1.900   3.291 105.000  1.00  0.00
ATOM    133  N   ASN   133       0.000   0.000 110.000  1.00  0.00
ATOM    134  N   ASN   134       3.800   0.000 110.000  1.00  0.00
ATOM    135  I   ILE   135       5.700   3.291 110.000  1.00  0.00
ATOM    136  N   ASN   136       3.800   6.582 110.000  1.00  0.00
ATOM    137  N   ASN   137       0.000   6.582 110.000  1.00  0.00
ATOM    138  S   SER   138      -1.900   3.291 110.000  1.00  0.00
ATOM    139  S   SER   139       0.000   0.000 115.000  1.00  0.00
ATOM    140  S   SER   140       3.800   0.000 115.000  1.00  0.00
ATOM    141  G   GLY   141       5.700   3.291 115.000  1.00  0.00
ATOM    142  M   MET   142       3.800   6.582 115.000  1.00  0.00
ATOM    143  N   ASN   143       0.000   6.582 115.000  1.00  0.00
ATOM    144  N   ASN   144      -1.900   3.291 115.000  1.00  0.00
ATOM    145  A   ALA   145       0.000   0.000 120.000  1.00  0.00
ATOM    146  S   SER   146       3.800   0.000 120.000  1.00  0.00
ATOM    147  A   ALA   147       5.700   3.291 120.000  1.00  0.00
ATOM    148  G   GLY   148       3.800   6.582 120.000  1.00  0.00
ATOM    149  L   LEU   149       0.000   6.582 120.000  1.00  0.00
ATOM    150  F   PHE   150      -1.900   3.291 120.000  1.00  0.00
ATOM    151  G   GLY   151       0.000   0.000 125.000  1.00  0.00
ATOM    152  S   SER   152       3.800   0.000 125.000  1.00  0.00
ATOM    153  K   LYS   153       5.700   3.291 125.000  1.00  0.00
ATOM    154  P   PRO   154       3.800   6.582 125.000  1.00  0.00
ATOM    155  A   ALA   155       0.000   6.582 125.000  1.00  0.00
ATOM    156  G   GLY   156      -1.900   3.291 125.000  1.00  0.00
ATOM    157  G   GLY   157       0.000   0.000 130.000  1.00  0.00
ATOM    158  T   THR   158       3.800   0.000 130.000  1.00  0.00
ATOM    159  S   SER   159       5.700   3.291 130.000  1.00  0.00
ATOM    160  L   LEU   160       3.800   6.582 130.000  1.00  0.00
ATOM    161  F   PHE   161       0.000   6.582 130.000  1.00  0.00
ATOM    162  G   GLY   162      -1.900   3.291 130.000  1.00  0.00
ATOM    163  N   ASN   163       0.000   0.000 135.000  1.00  0.00
ATOM    164  T   THR   164       3.800   0.000 135.000  1.00  0.00
ATOM    165  S   SER   165       5.700   3.291 135.000  1.00  0.00
ATOM    166  T   THR   166       3.800   6.582 135.000  1.00  0.00
ATOM    167  S   SER   167       0.000   6.582 135.000  1.00  0.00
ATOM    168  S   SER   168      -1.900   3.291 135.000  1.00  0.00
ATOM    169  A   ALA   169       0.000   0.000 140.000  1.00  0.00
ATOM    170  P   PRO   170       3.800   0.000 140.000  1.00  0.00
ATOM    171  A   ALA   171       5.700   3.291 140.000  1.00  0.00
ATOM    172  Q   GLN   172       3.800   6.582 140.000  1.00  0.00
ATOM    173  N   ASN   173       0.000   6.582 140.000  1.00  0.00
ATOM    174  Q   GLN   174      -1.900   3.291 140.000  1.00  0.00
ATOM    175  G   GLY   175       0.000   0.000 145.000  1.00  0.00
ATOM    176  M   MET   176       3.800   0.000 145.000  1.00  0.00
ATOM    177  F   PHE   177       5.700   3.291 145.000  1.00  0.00
ATOM    178  G   GLY   178       3.800   6.582 145.000  1.00  0.00
ATOM    179  A   ALA   179       0.000   6.582 145.000  1.00  0.00
ATOM    180  K   LYS   180      -1.900   3.291 145.000  1.00  0.00
ATOM    181  P   PRO   181       0.000   0.000 150.000  1.00  0.00
ATOM    182  A   ALA   182       3.800   0.000 150.000  1.00  0.00
ATOM    183  G   GLY   183       5.700   3.291 150.000  1.00  0.00
ATOM    184  T   THR   184       3.800   6.582 150.000  1.00  0.00
ATOM    185  S   SER   185       0.000   6.582 150.000  1.00  0.00
ATOM    186  L   LEU   186      -1.900   3.291 150.000  1.00  0.00
ATOM    187  F   PHE   187       0.000   0.000 155.000  1.00  0.00
ATOM    188  G   GLY   188       3.800   0.000 155.000  1.00  0.00
ATOM    189  N   ASN   189       5.700   3.291 155.000  1.00  0.00
ATOM    190  N   ASN   190       3.800   6.582 155.000  1.00  0.00
ATOM    191  A   ALA   191       0.000   6.582 155.000  1.00  0.00
ATOM    192  G   GLY   192      -1.900   3.291 155.000  1.00  0.00
ATOM    193  N   ASN   193       0.000   0.000 160.000  1.00  0.00
ATOM    194  T   THR   194       3.800   0.000 160.000  1.00  0.00
ATOM    195  T   THR   195       5.700   3.291 160.000  1.00  0.00
ATOM    196  T   THR   196       3.800   6.582 160.000  1.00  0.00
ATOM    197  G   GLY   197       0.000   6.582 160.000  1.00  0.00
ATOM    198  G   GLY   198      -1.900   3.291 160.000  1.00  0.00
ATOM    199  G   GLY   199       0.000   0.000 165.000  1.00  0.00
ATOM    200  L   LEU   200       3.800   0.000 165.000  1.00  0.00
ATOM    201  F   PHE   201       5.700   3.291 165.000  1.00  0.00
ATOM    202  G   GLY   202       3.800   6.582 165.000  1.00  0.00
ATOM    203  S   SER   203       0.000   6.582 165.000  1.00  0.00
ATOM    204  K   LYS   204      -1.900   3.291 165.000  1.00  0.00
ATOM    205  P   PRO   205       0.000   0.000 170.000  1.00  0.00
ATOM    206  T   THR   206       3.800   0.000 170.000  1.00  0.00
ATOM    207  G   GLY   207       5.700   3.291 170.000  1.00  0.00
ATOM    208  A   ALA   208       3.800   6.582 170.000  1.00  0.00
ATOM    209  T   THR   209       0.000   6.582 170.000  1.00  0.00
ATOM    210  S   SER   210      -1.900   3.291 170.000  1.00  0.00
ATOM    211  L   LEU   211       0.000   0.000 175.000  1.00  0.00
ATOM    212  F   PHE   212       3.800   0.000 175.000  1.00  0.00
ATOM    213  G   GLY   213       5.700   3.291 175.000  1.00  0.00
ATOM    214  S   SER   214       3.800   6.582 175.000  1.00  0.00
ATOM    215  S   SER   215       0.000   6.582 175.000  1.00  0.00
ATOM    216  N   ASN   216      -1.900   3.291 175.000  1.00  0.00
ATOM    217  N   ASN   217       0.000   0.000 180.000  1.00  0.00
ATOM    218  N   ASN   218       3.800   0.000 180.000  1.00  0.00
ATOM    219  N   ASN   219       5.700   3.291 180.000  1.00  0.00
ATOM    220  N   ASN   220       3.800   6.582 180.000  1.00  0.00
ATOM    221  N   ASN   221       0.000   6.582 180.000  1.00  0.00
ATOM    222  N   ASN   222      -1.900   3.291 180.000  1.00  0.00
ATOM    223  N   ASN   223       0.000   0.000 185.000  1.00  0.00
ATOM    224  S   SER   224       3.800   0.000 185.000  1.00  0.00
ATOM    225  N   ASN   225       5.700   3.291 185.000  1.00  0.00
ATOM    226  N   ASN   226       3.800   6.582 185.000  1.00  0.00
ATOM    227  I   ILE   227       0.000   6.582 185.000  1.00  0.00
ATOM    228  M   MET   228      -1.900   3.291 185.000  1.00  0.00
ATOM    229  S   SER   229       0.000   0.000 190.000  1.00  0.00
ATOM    230  A   ALA   230       3.800   0.000 190.000  1.00  0.00
ATOM    231  S   SER   231       5.700   3.291 190.000  1.00  0.00
ATOM    232  G   GLY   232       3.800   6.582 190.000  1.00  0.00
ATOM    233  G   GLY   233       0.000   6.582 190.000  1.00  0.00
ATOM    234  L   LEU   234      -1.900   3.291 190.000  1.00  0.00
ATOM    235  F   PHE   235       0.000   0.000 195.000  1.00  0.00
ATOM    236  G   GLY   236       3.800   0.000 195.000  1.00  0.00
ATOM    237  N   ASN   237       5.700   3.291 195.000  1.00  0.00
ATOM    238  Q   GLN   238       3.800   6.582 195.000  1.00  0.00
ATOM    239  Q   GLN   239       0.000   6.582 195.000  1.00  0.00
ATOM    240  Q   GLN   240      -1.900   3.291 195.000  1.00  0.00
ATOM    241  Q   GLN   241       0.000   0.000 200.000  1.00  0.00
ATOM    242  L   LEU   242       3.800   0.000 200.000  1.00  0.00
ATOM    243  Q   GLN   243       5.700   3.291 200.000  1.00  0.00
ATOM    244  Q   GLN   244       3.800   6.582 200.000  1.00  0.00
ATOM    245  Q   GLN   245       0.000   6.582 200.000  1.00  0.00
ATOM    246  P   PRO   246      -1.900   3.291 200.000  1.00  0.00
ATOM    247  Q   GLN   247       0.000   0.000 205.000  1.00  0.00
ATOM    248  M   MET   248       3.800   0.000 205.000  1.00  0.00
ATOM    249  Q   GLN   249       5.700   3.291 205.000  1.00  0.00
ATOM    250  C   CYS   250       3.800   6.582 205.000  1.00  0.00
ATOM    251  A   ALA   251       0.000   6.582 205.000  1.00  0.00
CONECT    1    2
CONECT    2    3
CONECT    3    4
CONECT    4    5
CONECT    5    6
CONECT    6    7
CONECT    7    8
CONECT    8    9
CONECT    9   10
CONECT   10   11
CONECT   11   12
CONECT   12   13
CONECT   13   14
CONECT   14   15
CONECT   15   16
CONECT   16   17
CONECT   17   18
CONECT   18   19
CONECT   19   20
CONECT   20   21
CONECT   21   22
CONECT   22   23
CONECT   23   24
CONECT   24   25
CONECT   25   26
CONECT   26   27
CONECT   27   28
CONECT   28   29
CONECT   29   30
CONECT   30   31
CONECT   31   32
CONECT   32   33
CONECT   33   34
CONECT   34   35
CONECT   35   36
CONECT   36   37
CONECT   37   38
CONECT   38   39
CONECT   39   40
CONECT   40   41
CONECT   41   42
CONECT   42   43
CONECT   43   44
CONECT   44   45
CONECT   45   46
CONECT   46   47
CONECT   47   48
CONECT   48   49
CONECT   49   50
CONECT   50   51
CONECT   51   52
CONECT   52   53
CONECT   53   54
CONECT   54   55
CONECT   55   56
CONECT   56   57
CONECT   57   58
CONECT   58   59
CONECT   59   60
CONECT   60   61
CONECT   61   62
CONECT   62   63
CONECT   63   64
CONECT   64   65
CONECT   65   66
CONECT   66   67
CONECT   67   68
CONECT   68   69
CONECT   69   70
CONECT   70   71
CONECT   71   72
CONECT   72   73
CONECT   73   74
CONECT   74   75
CONECT   75   76
CONECT   76   77
CONECT   77   78
CONECT   78   79
CONECT   79   80
CONECT   80   81
CONECT   81   82
CONECT   82   83
CONECT   83   84
CONECT   84   85
CONECT   85   86
CONECT   86   87
CONECT   87   88
CONECT   88   89
CONECT   89   90
CONECT   90   91
CONECT   91   92
CONECT   92   93
CONECT   93   94
CONECT   94   95
CONECT   95   96
CONECT   96   97
CONECT   97   98
CONECT   98   99
CONECT   99  100
CONECT  100  101
CONECT  101  102
CONECT  102  103
CONECT  103  104
CONECT  104  105
CONECT  105  106
CONECT  106  107
CONECT  107  108
CONECT  108  109
CONECT  109  110
CONECT  110  111
CONECT  111  112
CONECT  112  113
CONECT  113  114
CONECT  114  115
CONECT  115  116
CONECT  116  117
CONECT  117  118
CONECT  118  119
CONECT  119  120
CONECT  120  121
CONECT  121  122
CONECT  122  123
CONECT  123  124
CONECT  124  125
CONECT  125  126
CONECT  126  127
CONECT  127  128
CONECT  128  129
CONECT  129  130
CONECT  130  131
CONECT  131  132
CONECT  132  133
CONECT  133  134
CONECT  134  135
CONECT  135  136
CONECT  136  137
CONECT  137  138
CONECT  138  139
CONECT  139  140
CONECT  140  141
CONECT  141  142
CONECT  142  143
CONECT  143  144
CONECT  144  145
CONECT  145  146
CONECT  146  147
CONECT  147  148
CONECT  148  149
CONECT  149  150
CONECT  150  151
CONECT  151  152
CONECT  152  153
CONECT  153  154
CONECT  154  155
CONECT  155  156
CONECT  156  157
CONECT  157  158
CONECT  158  159
CONECT  159  160
CONECT  160  161
CONECT  161  162
CONECT  162  163
CONECT  163  164
CONECT  164  165
CONECT  165  166
CONECT  166  167
CONECT  167  168
CONECT  168  169
CONECT  169  170
CONECT  170  171
CONECT  171  172
CONECT  172  173
CONECT  173  174
CONECT  174  175
CONECT  175  176
CONECT  176  177
CONECT  177  178
CONECT  178  179
CONECT  179  180
CONECT  180  181
CONECT  181  182
CONECT  182  183
CONECT  183  184
CONECT  184  185
CONECT  185  186
CONECT  186  187
CONECT  187  188
CONECT  188  189
CONECT  189  190
CONECT  190  191
CONECT  191  192
CONECT  192  193
CONECT  193  194
CONECT  194  195
CONECT  195  196
CONECT  196  197
CONECT  197  198
CONECT  198  199
CONECT  199  200
CONECT  200  201
CONECT  201  202
CONECT  202  203
CONECT  203  204
CONECT  204  205
CONECT  205  206
CONECT  206  207
CONECT  207  208
CONECT  208  209
CONECT  209  210
CONECT  210  211
CONECT  211  212
CONECT  212  213
CONECT  213  214
CONECT  214  215
CONECT  215  216
CONECT  216  217
CONECT  217  218
CONECT  218  219
CONECT  219  220
CONECT  220  221
CONECT  221  222
CONECT  222  223
CONECT  223  224
CONECT  224  225
CONECT  225  226
CONECT  226  227
CONECT  227  228
CONECT  228  229
CONECT  229  230
CONECT  230  231
CONECT  231  232
CONECT  232  233
CONECT  233  234
CONECT  234  235
CONECT  235  236
CONECT  236  237
CONECT  237  238
CONECT  238  239
CONECT  239  240
CONECT  240  241
CONECT  241  242
CONECT  242  243
CONECT  243  244
CONECT  244  245
CONECT  245  246
CONECT  246  247
CONECT  247  248
CONECT  248  249
CONECT  249  250
CONECT  250  251
TER
"""
        self.expected_itp = (parent_directory / "resources/Nup49_lowcharge.itp").absolute().as_posix()
        self.expected_ndx = (parent_directory / "resources/Nup49_catpi.ndx").absolute().as_posix()
        self.name, self.residue_list = onebpagen.proteinreader.read_residue_list_file(self.example_file)
        self.potentials = {"BONDING":UniformHarmonicBondPotential(onebpadata.K_b, onebpadata.bl),
                             "ANGULAR":OnebpaAnglePotential(),
                             "DIHEDRAL":OnebpaDihedralPotential(),
                             "COULOMB": OnebpaCoulombPotential(150.0, 300),
                             "DISPERSION":OnebpaDispersionPotential()}
        self.catpipotentials = {"BONDING":UniformHarmonicBondPotential(onebpadata.K_b, onebpadata.bl),
                                "ANGULAR":OnebpaAnglePotential(),
                                "DIHEDRAL":OnebpaDihedralPotential(),
                                "COULOMB": OnebpaCoulombPotential(150.0, 300),
                                "DISPERSION":OnebpaDispersionPotential(),
                                "CATIONPI":OnebpaCationPiPotential()}
    def test_generate_protein_from_residue_list_file(self):
        """Test expected output produced.

        Returns
        -------
        None.

        """
        actual_protein = onebpagen.generate_protein_from_residue_list_file(self.example_file, self.potentials)
        self.assertMultiLineEqual(self.expected_pdb_contents, actual_protein.to_pdb())
        with open(self.expected_itp, "r") as exp_itp:
            expected_itp_contents = exp_itp.read()
            self.assertMultiLineEqual(expected_itp_contents, actual_protein.to_itp(actual_protein.name))
    def test_generate_cationpi_protein_from_residue_list(self):
        """Test expected output produced.

        Returns
        -------
        None.

        """
        actual_protein = onebpagen.generate_cationpi_protein_from_residue_list(self.name,
                                                                      self.residue_list,
                                                                      self.potentials,
                                                                      position_generator=onebpagen.coordgen.generate_bead_coil)
        self.assertMultiLineEqual(self.expected_pdb_contents, actual_protein.to_pdb())
        with open(self.expected_itp, "r") as exp_itp:
            expected_itp_contents = exp_itp.read()
            self.assertMultiLineEqual(expected_itp_contents, actual_protein.to_itp(actual_protein.name))
        expected_ndx_contents = {'MOLECULE': ['1', '2', '3', '4', '5', '6', '7', '8', '9', '10', '11', '12', '13', '14', '15', '16', '17', '18', '19', '20', '21', '22', '23', '24', '25', '26', '27', '28', '29', '30', '31', '32', '33', '34', '35', '36', '37', '38', '39', '40', '41', '42', '43', '44', '45', '46', '47', '48', '49', '50', '51', '52', '53', '54', '55', '56', '57', '58', '59', '60', '61', '62', '63', '64', '65', '66', '67', '68', '69', '70', '71', '72', '73', '74', '75', '76', '77', '78', '79', '80', '81', '82', '83', '84', '85', '86', '87', '88', '89', '90', '91', '92', '93', '94', '95', '96', '97', '98', '99', '100', '101', '102', '103', '104', '105', '106', '107', '108', '109', '110', '111', '112', '113', '114', '115', '116', '117', '118', '119', '120', '121', '122', '123', '124', '125', '126', '127', '128', '129', '130', '131', '132', '133', '134', '135', '136', '137', '138', '139', '140', '141', '142', '143', '144', '145', '146', '147', '148', '149', '150', '151', '152', '153', '154', '155', '156', '157', '158', '159', '160', '161', '162', '163', '164', '165', '166', '167', '168', '169', '170', '171', '172', '173', '174', '175', '176', '177', '178', '179', '180', '181', '182', '183', '184', '185', '186', '187', '188', '189', '190', '191', '192', '193', '194', '195', '196', '197', '198', '199', '200', '201', '202', '203', '204', '205', '206', '207', '208', '209', '210', '211', '212', '213', '214', '215', '216', '217', '218', '219', '220', '221', '222', '223', '224', '225', '226', '227', '228', '229', '230', '231', '232', '233', '234', '235', '236', '237', '238', '239', '240', '241', '242', '243', '244', '245', '246', '247', '248', '249', '250', '251'], 'CHAIN': ['1', '3', '4', '5', '7', '8', '9', '10', '11', '12', '13', '14', '15', '17', '18', '19', '20', '21', '22', '23', '24', '25', '26', '27', '28', '29', '30', '32', '34', '35', '36', '37', '38', '39', '40', '41', '42', '43', '44', '45', '46', '47', '48', '49', '51', '52', '54', '55', '56', '57', '58', '59', '60', '61', '62', '63', '64', '66', '67', '68', '69', '70', '71', '72', '73', '74', '75', '76', '78', '79', '80', '81', '82', '83', '84', '85', '86', '87', '89', '90', '92', '93', '94', '95', '96', '97', '98', '99', '100', '101', '102', '104', '105', '106', '107', '108', '109', '110', '111', '112', '113', '114', '116', '117', '118', '119', '120', '121', '122', '123', '125', '126', '128', '129', '130', '131', '132', '133', '134', '135', '136', '137', '138', '139', '140', '141', '142', '143', '144', '145', '146', '147', '148', '149', '151', '152', '154', '155', '156', '157', '158', '159', '160', '162', '163', '164', '165', '166', '167', '168', '169', '170', '171', '172', '173', '174', '175', '176', '178', '179', '181', '182', '183', '184', '185', '186', '188', '189', '190', '191', '192', '193', '194', '195', '196', '197', '198', '199', '200', '202', '203', '205', '206', '207', '208', '209', '210', '211', '213', '214', '215', '216', '217', '218', '219', '220', '221', '222', '223', '224', '225', '226', '227', '228', '229', '230', '231', '232', '233', '234', '236', '237', '238', '239', '240', '241', '242', '243', '244', '245', '246', '247', '248', '249', '250', '251'], 'RK': ['6', '53', '91', '124', '153', '180', '204'], 'FYW': ['2', '16', '31', '33', '50', '65', '77', '88', '103', '115', '127', '150', '161', '177', '187', '201', '212', '235']}
        self.assertDictEqual(expected_ndx_contents, actual_protein.to_ndx())
    def test_generate_protein_from_residue_list(self):
        """Test expected output produced.

        Returns
        -------
        None.

        """
        actual_protein = onebpagen.generate_protein_from_residue_list(self.name,
                                                                      self.residue_list,
                                                                      self.potentials,
                                                                      position_generator=onebpagen.coordgen.generate_bead_coil)
        self.assertMultiLineEqual(self.expected_pdb_contents, actual_protein.to_pdb())
        with open(self.expected_itp, "r") as exp_itp:
            expected_itp_contents = exp_itp.read()
            self.assertMultiLineEqual(expected_itp_contents, actual_protein.to_itp(actual_protein.name))
    def test_create_monomers(self):
        """Test expected output produced.

        Returns
        -------
        None.

        """
        expected_monomers = {
                         0:OnebpaMonomer("MET", [0.0,0.0,0.0], 0, 1),
                         1:OnebpaMonomer("PHE", [3.800,0.0,0.0], 1, 2),
                         2:OnebpaMonomer("GLY", [5.700, 3.291,0.0], 2, 3),
                         3:OnebpaMonomer("LEU", [3.800, 6.582,0.0], 3, 4),
                         4:OnebpaMonomer("ASN", [0.0, 6.582, 0.0], 4, 5),
            }
        input_positions = onebpagen.coordgen.generate_bead_coil(5)
        input_residues = ["MET", "PHE", "GLY", "LEU", "ASN"]
        actual_monomers = onebpagen.create_monomers(input_residues, input_positions)
        self.assertDictEqual(expected_monomers, actual_monomers)
    
        
        
