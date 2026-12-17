/*This currently uses a brute force search for a reasonable, as judged by AIC, contiguous binning
 It is biased towards using less bins, while not sacrificing too much AIC fitness.
The run time approximately doubles when the finest binning is increased by 1.
For data sets with a few thousand records it takes several minutes to search through 10 bins or less
I may potentially develop a genetic algorithm based search to explore finer binning.

Response syntax:
  resp_var=y             Ordinary single response
  resp_var=y             Single-column 0/1 response with dist=binomial or binary
  resp_var=events/trials Grouped binomial response with dist=binomial

Single-column binomial responses are fitted with DIST=BINARY.
Grouped binomial responses retain DIST=BINOMIAL.
*/

%macro opt_cont_bin
(
data=
,resp_var= /*Response variable or events/trials*/
,ind_var= /*Single predictor variable*/
,dist= /*Distribution for Proc GLIMMIX*/
,link= /*Link for Proc GLIMMIX*/
,bin_type= /*bucket,quantile*/
,bin_num_max= /*Finest Binning*/
);

%local grouped events_var trials_var model_dist mod_var
       dsid rc iv_bin_num i col_list best_fit used_bin_count
       curr_bin_count curr_fit used_bin;

/*Determine whether the response is a variable or an events/trials expression.*/
%let grouped=0;
%let events_var=;
%let trials_var=;
%let model_dist=&dist.;

%if %length(%superq(resp_var))=0 or %length(%superq(dist))=0 %then %do;
    %put ERROR: Specify RESP_VAR and DIST.;
    %return;
%end;

%if %index(%superq(resp_var),%str(/)) > 0 %then %do;
    %let grouped=1;

    %if %sysfunc(countc(%superq(resp_var),%str(/))) ne 1 %then %do;
        %put ERROR: Use a single events/trials expression for grouped binomial data.;
        %return;
    %end;

    %let events_var=%scan(%superq(resp_var),1,%str(/ ));
    %let trials_var=%scan(%superq(resp_var),2,%str(/ ));

    %if %length(%superq(events_var))=0 or
        %length(%superq(trials_var))=0 %then %do;
        %put ERROR: Specify both events and trials variables.;
        %return;
    %end;

    %if %upcase(&dist.) ne BINOMIAL %then %do;
        %put ERROR: Events/trials response syntax requires DIST=BINOMIAL.;
        %return;
    %end;
%end;
%else %if %upcase(&dist.)=BINOMIAL %then %do;
    /*A single 0/1 response is a Bernoulli variable.*/
    %let model_dist=binary;
%end;

/*Check that only the variables required by this invocation exist.*/
%let dsid=%sysfunc(open(&data.,i));
%if &dsid.=0 %then %do;
    %put ERROR: Cannot open input data set &data..;
    %return;
%end;
%if %sysfunc(varnum(&dsid.,&ind_var.))=0 %then %do;
    %let rc=%sysfunc(close(&dsid.));
    %put ERROR: Predictor variable &ind_var. does not exist.;
    %return;
%end;
%if &grouped.=1 %then %do;
    %if %sysfunc(varnum(&dsid.,&events_var.))=0 or
        %sysfunc(varnum(&dsid.,&trials_var.))=0 %then %do;
        %let rc=%sysfunc(close(&dsid.));
        %put ERROR: Grouped binomial responses require the specified events and trials columns.;
        %return;
    %end;
%end;
%else %do;
    %if %sysfunc(varnum(&dsid.,&resp_var.))=0 %then %do;
        %let rc=%sysfunc(close(&dsid.));
        %put ERROR: Response variable &resp_var. does not exist.;
        %return;
    %end;
%end;
%let rc=%sysfunc(close(&dsid.));

ods graphics off;
ods exclude all;
ods noresults;

/*Determining if bin_num_max exceeds distinct variable values and correcting*/

Proc sql;
select count(distinct &ind_var.)
into :iv_bin_num
from &data.;
quit;

%If %sysevalf(&iv_bin_num.-&bin_num_max.) < 0 %then %do;
%let bin_num_max=&iv_bin_num.;
%end;

/*Coding all possible contiguous binning schemes <= bin_num_max for predictor variable*/

data temp1;
array x[&bin_num_max.];
array y[&bin_num_max.];
n=dim(x);
k=-1;
nsubs=2**n;
do i=0 to nsubs;
if i=0 then
do h=1 to &bin_num_max.;
x[h]=1;
end;
else
rc=graycode(k, of x[*]);
do j=1 to &bin_num_max;
if j = 1 then y[1]=x[1];
else y[j]=x[j]+y[j-1];
end;
output;
drop x1-x&bin_num_max. n k nsubs i j rc h;
end;
run;

/*Removing the no breakpoint indicator for the smallest bin*/

data temp2;
set temp1;
ID=_n_;
where y1<>0;
run;

/*For use in later joining the binning schemes to the data*/

proc transpose data = temp2 out= temp3;
run;

/*Mapping finest binning to data*/

proc sql noprint outobs=1;
select case
    when &grouped.=1 then "&events_var. &trials_var. &ind_var."
    else "&resp_var. &ind_var."
end
into :mod_var trimmed
from &data.;
quit;

proc hpbin data=&data. output=temp4 numbin=&bin_num_max. &bin_type.;
input &ind_var.;
id
&mod_var.
;
ODS output mapping=bin_mapping;
run;

data temp5;
set temp4;
rename bin_&ind_var.=iv_rank;
run;

/*Joining binning schemes to data*/

%let col_list=t3.col3;
%do i = 4 %to %sysevalf(2**(&bin_num_max.-1)+1);
%let col_list=&col_list.,t3.col&i.;
%end;

proc sql;
create table temp6 as
select
%if &grouped.=1 %then %do;
    t5.&events_var.,
    t5.&trials_var.,
%end;
%else %do;
    t5.&resp_var.,
%end;
t5.&ind_var.,
t5.iv_rank,
&col_list.
from
temp5 as t5
inner join
temp3 as t3
on
t5.iv_rank=t3.col1
where
t3._name_<>"ID";
quit;

/*Iterating through binning schemes and recording AIC fitness value*/

%let best_fit=%sysevalf(10**12);
%let used_bin_count=&bin_num_max.;
%let used_bin=;

%do i = 3 %to %sysevalf(2**(&bin_num_max.-1)+1);

Proc sql;
select count(distinct col&i.)
into :curr_bin_count
from temp6;
quit;

/* It's probably more theoretically sound to use Laplace's method with a Random Intercept to mitigate possible model misspecification.
However, this can result in convergence issues for some of the iterations.  It's safer to use the default method without a random intercept,
which is a GLM instead of a GLMM*/

/*Avoid using a fit table left over from a previous candidate.*/
%if %sysfunc(exist(work.fit)) %then %do;
    proc datasets nolist lib=work;
        delete fit;
    quit;
%end;

proc glimmix data=temp6 /*method=laplace*/;

class
col&i.
;

model
&resp_var. =
col&i.
/
dist=&model_dist.
link=&link.
/* solution */
;
/* random  */
/* Intercept */
/* ; */

ods output FitStatistics=fit;

run;

/*Using AIC because it is an asymptotic measure of expected KL information loss on a replicate data set.
KL information loss is a generalization of mean square error, and for normal distributions they are equivalent*/

/*Reset AIC for every candidate and extract it at full precision.*/
%let curr_fit=.;
%if %sysfunc(exist(work.fit)) %then %do;
    proc sql noprint;
    select max(value) format=best32.
    into :curr_fit trimmed
    from fit
    where upcase(scan(strip(Descr),1,' ('))='AIC';
    quit;
%end;

/*The original selection rule favors fewer bins when the AIC fit is reasonable.
The sequential baseline is updated when AIC improves by at least one unit.
It is not necessarily the global minimum of all evaluated AIC values.*/

%if %sysevalf((&curr_fit.) ne .,boolean) %then %do;

    /*Update baseline if AIC improves by at least 1 unit.*/
    %if %sysevalf(((&curr_fit.) - (&best_fit.)) <= -1, boolean)
        %then %do;
        %let best_fit=&curr_fit.;
        %let used_bin_count=&curr_bin_count.;
        %let used_bin=&i.;
    %end;

    /*Prefer fewer bins when AIC is within 1 unit of the baseline.*/
    %if %sysevalf(
        (((&curr_fit.) - (&best_fit.)) <= 1) and
        (&curr_bin_count. < &used_bin_count.),
        boolean
    ) %then %do;
        %let used_bin_count=&curr_bin_count.;
        %let used_bin=&i.;
    %end;

%end;
%else %do;
    %put WARNING: Candidate &i. did not return an ordinary AIC. Skipping.;
%end;

%end;

%if %length(%superq(used_bin))=0 %then %do;
    %put ERROR: No binning scheme was selected. Inspect the PROC GLIMMIX log.;
    ods graphics on;
    ods exclude none;
    ods results;
    %goto cleanup;
%end;

/*Mapping the selected binning back to data. */

proc sql;
create table temp7 as
select distinct
min(col1) as iv_lb,
col&used_bin. as bin
from
temp3
where
_name_<>"ID"
group by
col&used_bin.;

create table temp7a as
select
col&used_bin. as bin,
count(col&used_bin.) as n
from
temp6
group by
col&used_bin.;

create table result as
select
t7.bin as Bin,
min(t5.&ind_var) as LB,
t7a.n as n
from
temp7 as t7
inner join
temp5 as t5
on
t7.iv_lb=t5.iv_rank
inner join
temp7a as t7a
on
t7.bin=t7a.bin
group by
t7.bin,
t7a.n;
quit;

ods graphics on;
ods exclude none;
ods results;

proc print data=result;
run;

%cleanup:
proc datasets nolist lib=work;
 delete temp1-temp7 temp7a fit;
quit;

%mend;
