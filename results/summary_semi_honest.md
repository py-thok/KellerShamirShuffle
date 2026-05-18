# Semi-honest benchmark summary

|scale|case|protocol|source|offline_comm|online_comm|offline_round|online_round|offline_time_sec|online_time_sec|total_time_sec|status|
|---|---|---|---|---|---|---|---|---|---|---|---|
|scale_sz|n=3, sz=16384|baseline|keller_shuffle|2.3593e+07|9.43718e+06|28|108|2.12955|2.6617|4.79125|OK|
|scale_sz|n=3, sz=16384|ours|keller_based_our_shuffle|3.38166e+07|349525|83|3|3.79135|0.0826546|3.874|OK|
|scale_sz|n=3, sz=65536|baseline|keller_shuffle|1.08353e+08|4.33411e+07|32|124|7.80236|4.7158|12.5182|OK|
|scale_sz|n=3, sz=65536|ours|keller_based_our_shuffle|1.5484e+08|1.3981e+06|95|3|11.2342|0.145341|11.3795|OK|
|scale_sz|n=3, sz=262144|baseline|keller_shuffle|4.89335e+08|1.95734e+08|36|140|34.1709|13.0465|47.2174|OK|
|scale_sz|n=3, sz=262144|ours|keller_based_our_shuffle|6.97653e+08|5.59241e+06|107|3|46.3129|0.434703|46.7476|OK|
|scale_sz|n=3, sz=1048576|baseline|keller_shuffle|2.18104e+09|8.72415e+08|40|156|152.051|49.7004|201.751|OK|
|scale_sz|n=3, sz=1048576|ours|keller_based_our_shuffle|3.10378e+09|2.23696e+07|119|3|200.549|1.52904|202.078|OK|
|scale_sz|n=3, sz=4194304|baseline|keller_shuffle|9.61894e+09|3.84757e+09|44|172|680.428|212.988|893.417|OK|
|scale_sz|n=3, sz=4194304|ours|keller_based_our_shuffle|1.36678e+10|8.94785e+07|131|3|903.047|5.95682|909.003|OK|
|scale_n|n=3, sz=65536|baseline|keller_shuffle|1.08353e+08|4.33411e+07|32|124|7.80236|4.7158|12.5182|OK|
|scale_n|n=3, sz=65536|ours|keller_based_our_shuffle|1.5484e+08|1.3981e+06|95|3|11.2342|0.145341|11.3795|OK|
|scale_n|n=6, sz=65536|baseline|keller_shuffle|3.79235e+08|9.75176e+07|32|248|29.9542|9.66304|39.6173|OK|
|scale_n|n=6, sz=65536|ours|keller_based_our_shuffle|4.88287e+08|1.74763e+06|95|5|36.5107|0.264485|36.7752|OK|
|scale_n|n=9, sz=65536|baseline|keller_shuffle|7.94588e+08|1.4447e+08|32|310|84.0536|13.1161|97.1697|OK|
|scale_n|n=9, sz=65536|ours|keller_based_our_shuffle|9.64224e+08|1.86414e+06|95|6|93.0453|0.36311|93.4084|OK|
|scale_n|n=12, sz=65536|baseline|keller_shuffle|1.35577e+09|1.99098e+08|32|434|171.985|18.6333|190.618|OK|
|scale_n|n=12, sz=65536|ours|keller_based_our_shuffle|1.59786e+09|1.92239e+06|95|8|185.514|0.505131|186.019|OK|
|scale_n|n=15, sz=65536|baseline|keller_shuffle|2.06304e+09|2.4271e+08|32|496|335.619|22.2003|357.82|OK|
|scale_n|n=15, sz=65536|ours|keller_based_our_shuffle|2.37181e+09|1.95734e+06|95|9|343.556|0.610971|344.167|OK|
