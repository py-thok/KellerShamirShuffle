# Malicious benchmark summary

|scale|case|protocol|source|offline_comm|online_comm|offline_round|online_round|offline_time_sec|online_time_sec|total_time_sec|status|
|---|---|---|---|---|---|---|---|---|---|---|---|
|scale_sz|n=3, sz=1024|baseline|keller_shuffle|5914848|937536|25|114|1.13311|2.34202|3.47513|OK|
|scale_sz|n=3, sz=1024|ours|keller_based_our_shuffle|12188352|246080|105|13|3.4039|0.288672|3.69257|OK|
|scale_sz|n=3, sz=4096|baseline|keller_shuffle|28639456|4526400|29|138|4.41376|3.16639|7.58014|OK|
|scale_sz|n=3, sz=4096|ours|keller_based_our_shuffle|57253824|983360|125|13|9.62933|0.369421|9.99875|OK|
|scale_sz|n=3, sz=16384|baseline|keller_shuffle|134480288|21238848|33|162|17.395|5.05788|22.4528|OK|
|scale_sz|n=3, sz=16384|ours|keller_based_our_shuffle|263071296|3932480|145|13|31.6578|0.680855|32.3387|OK|
|scale_sz|n=3, sz=65536|baseline|keller_shuffle|617612640|97523520|37|186|70.0484|11.829|81.8773|OK|
|scale_sz|n=3, sz=65536|ours|keller_based_our_shuffle|1188573504|15728960|165|13|124.575|1.71322|126.289|OK|
|scale_sz|n=3, sz=262144|baseline|keller_shuffle|2789217664|440408640|41|210|350.726|48.5219|399.248|OK|
|scale_sz|n=3, sz=262144|ours|keller_based_our_shuffle|5299523712|62914880|185|13|651.57|5.67727|657.247|OK|
|scale_n|n=3, sz=4096|baseline|keller_shuffle|28639456|4526400|29|138|4.41376|3.16639|7.58014|OK|
|scale_n|n=3, sz=4096|ours|keller_based_our_shuffle|57253824|983360|125|13|9.62933|0.369421|9.99875|OK|
|scale_n|n=6, sz=4096|baseline|keller_shuffle|162039760|22632000|29|276|33.206|8.00682|41.2128|OK|
|scale_n|n=6, sz=4096|ours|keller_based_our_shuffle|327560480|3190992|125|16|59.8174|0.620696|60.4381|OK|
|scale_n|n=9, sz=4096|baseline|keller_shuffle|364174336|54316800|29|414|134.74|14.3467|149.087|OK|
|scale_n|n=9, sz=4096|ours|keller_based_our_shuffle|747116800|6531072|125|19|214.575|1.06947|215.644|OK|
|scale_n|n=12, sz=4096|baseline|keller_shuffle|704689216|99580800|29|552|352.138|20.0094|372.147|OK|
|scale_n|n=12, sz=4096|ours|keller_based_our_shuffle|1443084896|11071232|125|22|578.977|1.63306|580.61|OK|
|scale_n|n=15, sz=4096|baseline|keller_shuffle|1078880992|158424000|29|690|787.886|28.703|816.589|OK|
|scale_n|n=15, sz=4096|ours|keller_based_our_shuffle|2223732896|16771136|125|25|1373.01|1.98632|1374.99|OK|
