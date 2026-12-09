#include <Rcpp.h>
#include <Rversion.h>
#include <climits>
#include <cmath>
#include <unordered_set>
#include <unordered_map>
using namespace Rcpp;

namespace {
// Shallow-copy the small template, not the forest or its columns. Its exact R
// attributes (including the row-name convention) come from the old constructor.
List shallow_list(SEXP x) { return List(Rf_shallow_duplicate(x)); }
List frame(List cols, int n) {
  cols.attr("class") = "data.frame";
  cols.attr("row.names") = n ? IntegerVector::create(NA_INTEGER,-n) : IntegerVector(0);
  return cols;
}
SEXP select_rows(SEXP v, const IntegerVector& idx) {
  const int n=idx.size();
  Shield<SEXP> out(Rf_allocVector(TYPEOF(v),n));
  for(int i=0;i<n;++i) {
    const int k=idx[i]-1;
    switch(TYPEOF(v)) {
    case INTSXP: INTEGER(out)[i]=INTEGER_ELT(v,k); break;
    case REALSXP: REAL(out)[i]=REAL_ELT(v,k); break;
    case LGLSXP: LOGICAL(out)[i]=LOGICAL_ELT(v,k); break;
    case STRSXP: SET_STRING_ELT(out,i,STRING_ELT(v,k)); break;
    case CPLXSXP: COMPLEX(out)[i]=COMPLEX(v)[k]; break;
    case RAWSXP: RAW(out)[i]=RAW(v)[k]; break;
    default: stop("275: unsupported plain cohort column");
    }
  }
  return out;
}
SEXP one(SEXP v, int k) {
  Shield<SEXP> out(Rf_allocVector(TYPEOF(v),1));
  switch(TYPEOF(v)) {
  case INTSXP: INTEGER(out)[0]=INTEGER_ELT(v,k); break;
  case REALSXP: REAL(out)[0]=REAL_ELT(v,k); break;
  case LGLSXP: LOGICAL(out)[0]=LOGICAL_ELT(v,k); break;
  case STRSXP: SET_STRING_ELT(out,0,STRING_ELT(v,k)); break;
  case CPLXSXP: COMPLEX(out)[0]=COMPLEX(v)[k]; break;
  case RAWSXP: RAW(out)[0]=RAW(v)[k]; break;
  default: stop("274: unsupported plain cohort column");
  }
  return out;
}
List attach_affected(const List& e, const List& a) {
  const int n=e.size(); List out(n+1); CharacterVector names(n+1), old=e.names();
  for(int j=0;j<n;++j) {out[j]=e[j]; names[j]=old[j];}
  out[n]=a; names[n]="affected_cohorts"; out.attr("names")=names;
  Rf_copyMostAttrib(e,out);
  return out;
}
int checked_int(SEXP x) { return as<int>(x); }
void add_checked(int& a,int b) {
  if(a==NA_INTEGER || b==NA_INTEGER || (long long)a+b>INT_MAX || (long long)a+b< -INT_MAX)
    stop("274: summary counter outside integer range");
  a+=b;
}
// R 4.6 hides ATTRIB; use the documented attribute-count accessor.
// Older R versions retain the equivalent legacy accessor.
bool no_attributes(SEXP x) {
#if R_VERSION >= R_Version(4, 6, 0)
  return R_getAttribCount(x) == 0;
#else
  return ATTRIB(x) == R_NilValue;
#endif
}
bool plain_numeric(SEXP x) {return (TYPEOF(x)==INTSXP || TYPEOF(x)==REALSXP) && no_attributes(x);}
double num(SEXP x,int i) { if(TYPEOF(x)==INTSXP) {int a=INTEGER_ELT(x,i);return a==NA_INTEGER?NA_REAL:a;}return REAL_ELT(x,i); }
}

// [[Rcpp::export(rng = false)]]
List basefire_event_batch_274(List raw, List cohorts, int n_cohorts,
    IntegerVector region_index, double cell_area, CharacterVector region_names,
    SEXP current_time, List event_template, List affected_empty, List affected_one,
    Function affected_fun, Function event_fun, List prepared) {
  const SEXP opt = Rf_GetOption1(Rf_install("landisR.fire.multicell_native"));
  const bool multi_native = !(TYPEOF(opt)==LGLSXP && Rf_length(opt)==1 && LOGICAL_ELT(opt,0)==FALSE);
  const int n=raw.size(); List updated(n), events(n);
  // The first event of each multicell size supplies exact historical R attributes.
  // Store only its index in the already protected result list.
  std::unordered_map<int,int> size_templates;
  IntegerVector log_ids(n), ignition_ids(n), checked(n), killed(n), burned_sites(n), region_sites(region_names.size());
  NumericVector log_severity(n); int ne=0,nl=0,total=0;
  for(int i=0;i<n;++i) {
    if((i&4095)==0) checkUserInterrupt();
    List e=raw[i];
    if(e.containsElementNamed("event_member") || e.containsElementNamed("event_occupied") || e.containsElementNamed("last_fire_year") || e.containsElementNamed("affected_cohorts"))
      stop("270C: instantane complet ou journal deja construit dans raw_events");
    IntegerVector idx=e["killed_cohort_rows"]; int nk=checked_int(e["cohorts_killed"]);
    if(idx.size()!=nk) stop("270C: indices des cohortes mortes incoherents");
    std::unordered_set<int> seen;
    for(int j=0;j<nk;++j) {int k=idx[j];if(k<1 || k>n_cohorts || (nk>1 && !seen.insert(k).second)) stop("270C: indices des cohortes mortes incoherents");}
    List a;
    if(nk==0) a=affected_empty;
    else if(nk==1) {
      a=shallow_list(affected_one);
      for(int j=0;j<cohorts.size();++j) { Shield<SEXP> scalar(one(cohorts[j],idx[0]-1)); a[j]=static_cast<SEXP>(scalar); }
      a[cohorts.size()]=idx;
    } else if (multi_native) {
      a=shallow_list(affected_one);
      for(int j=0;j<cohorts.size();++j) { Shield<SEXP> col(select_rows(cohorts[j],idx)); a[j]=static_cast<SEXP>(col); }
      a[cohorts.size()]=idx;
      a[cohorts.size()+1]=CharacterVector(nk,"killed");
      a.attr("row.names")=IntegerVector::create(NA_INTEGER,-nk);
    } else a=as<List>(affected_fun(cohorts,idx,true));
    List full=attach_affected(e,a); updated[i]=full;
    List cells=e["cells"]; IntegerVector ids=cells["cell_id"]; LogicalVector burn=cells["burned"]; NumericVector severity=cells["severity"];
    if(ids.size()!=burn.size() || ids.size()!=severity.size()) stop("274: inconsistent cells");
    int nb=0; for(int j=0;j<burn.size();++j) {if(burn[j]==NA_LOGICAL) stop("274: missing burned flag");if(burn[j]) {++nb;}}
    if(nb==1 || (nb>1 && multi_native)) {
      // Preserve the exact historical template for each event cardinality.
      int ignition=checked_int(e["initiation_cell_id"]), src=checked_int(e["initiation_cell_index"]);
      if(ignition==NA_INTEGER || src<1 || src>region_index.size()) stop("274: invalid ignition");
      int ri=region_index[src-1]-1; IntegerVector targets=e["size_targets"];
      if(ri<0 || ri>=targets.size() || ri>=region_names.size()) stop("274: invalid fire region");
      List prototype=event_template;
      if(nb>1) {
        auto found=size_templates.find(nb);
        if(found==size_templates.end()) {
          RObject first=event_fun(full,prepared,current_time,i+1);
          if(first.isNULL()) stop("275: missing multicell template");
          prototype=as<List>(first);
          size_templates.emplace(nb,ne);
        } else { SEXP previous=events[found->second]; prototype=List(previous); }
      }
      List ev=shallow_list(prototype), sd=shallow_list(ev["severity"]), spread=shallow_list(ev["spread"]), md=shallow_list(ev["metadata"]);
      IntegerVector cell(nb); NumericVector sev(nb);
      bool found=false; int at=0; std::unordered_set<int> cell_seen;
      for(int j=0;j<burn.size();++j) if(burn[j]) {
        const int cid=ids[j];
        if(cid==NA_INTEGER || (nb>1 && !cell_seen.insert(cid).second)) stop("275: invalid burned cell ids");
        if(cid==ignition) found=true;
        cell[at]=cid;sev[at]=severity[j];++at;
      }
      if(!found) stop("275: ignition is not a burned cell");
      ev["ignition_cell"]=nb==1 ? cell : IntegerVector::create(ignition); ev["cells"]=cell;
      sd["cell_id"]=cell;sd["severity"]=sev;ev["severity"]=sd;
      spread["cell_id"]=cell;ev["spread"]=spread;
      ev["target_area"]=NumericVector::create(static_cast<double>(targets[ri])*cell_area);
      ev["actual_area"]=NumericVector::create(static_cast<double>(checked_int(e["total_sites_in_event"]))*cell_area);
      ev["fire_region"]=CharacterVector::create(region_names[ri]);
      md["event_id"]=i+1;md["sites_checked"]=e["num_site_checked"];md["cohorts_killed"]=e["cohorts_killed"];
      md["average_event_severity"]=e["severity"];md["size_targets"]=e["size_targets"];md["sites_in_event"]=e["sites_in_event"];
      md["wind_direction_raw"]=e["wind_direction_raw"];md["wind_direction"]=e["wind_direction"];md["wind_speed"]=e["wind_speed"];
      ev["metadata"]=md;events[ne++]=ev;
    } else if(nb>1) {
      // Preserve the exact historical constructor for multi-cell events.
      RObject ev=event_fun(full,prepared,current_time,i+1);if(ev.isNULL()) stop("274: missing multicell event");events[ne++]=ev;
    }
    double sev=as<double>(e["severity"]);if(!std::isfinite(sev)) stop("274: invalid event severity");
    if(sev>0) {
      log_ids[nl]=i+1;ignition_ids[nl]=checked_int(e["initiation_cell_id"]);checked[nl]=checked_int(e["num_site_checked"]);killed[nl]=nk;
      log_severity[nl]=sev;int bs=checked_int(e["total_sites_in_event"]);burned_sites[nl]=bs;add_checked(total,bs);
      IntegerVector sites=e["sites_in_event"];if(sites.size()!=region_sites.size()) stop("274: invalid region summary");
      for(int j=0;j<sites.size();++j) {int a=region_sites[j];add_checked(a,sites[j]);region_sites[j]=a;}++nl;
    }
  }
  List ev(ne);for(int i=0;i<ne;++i)ev[i]=events[i];
  IntegerVector li(nl),ii(nl),ch(nl),ki(nl),bs(nl);NumericVector sv(nl);
  for(int i=0;i<nl;++i) {li[i]=log_ids[i];ii[i]=ignition_ids[i];ch[i]=checked[i];ki[i]=killed[i];bs[i]=burned_sites[i];sv[i]=log_severity[i];}
  return List::create(_["raw_events"]=updated,_["events"]=ev,_["log_ids"]=li,_["ignition_ids"]=ii,_["checked"]=ch,_["killed"]=ki,_["burned_sites"]=bs,_["log_severity"]=sv,_["n_logged"]=nl,_["summary_total_sites"]=total,_["summary_region_sites"]=region_sites);
}

// [[Rcpp::export(rng = false)]]
SEXP basefire_requests_batch_274(List raw) {
  long long total=0;
  for(int i=0;i<raw.size();++i) {
    List e=raw[i];if(!e.containsElementNamed("affected_cohorts"))return R_NilValue;SEXP av=e["affected_cohorts"];if(!Rf_inherits(av,"data.frame"))return R_NilValue;List a(av);
    if(!a.containsElementNamed("cell_id")||!a.containsElementNamed("species_code")||!a.containsElementNamed("age")||!a.containsElementNamed("biomass")) return R_NilValue;
    SEXP c=a["cell_id"],s=a["species_code"],g=a["age"],b=a["biomass"];
    if(TYPEOF(c)!=INTSXP || TYPEOF(s)!=STRSXP || !no_attributes(c) || !no_attributes(s) || !plain_numeric(g)||!plain_numeric(b)) return R_NilValue;
    int n=Rf_length(c);if(Rf_length(s)!=n||Rf_length(g)!=n||Rf_length(b)!=n)return R_NilValue;
    total+=n;if(total>INT_MAX)return R_NilValue;
  }
  int n=static_cast<int>(total),p=0,v=0;
  IntegerVector visit(n),cell(n),age(n),above(n),requested(n);CharacterVector species(n),prescription(n);
  for(int i=0;i<raw.size();++i) {
    List e=raw[i],a=e["affected_cohorts"];IntegerVector c=a["cell_id"];CharacterVector s=a["species_code"];SEXP g=a["age"],b=a["biomass"];
    for(int j=0;j<c.size();++j) {
      double ag=num(g,j),bm=num(b,j);
      if(c[j]==NA_INTEGER || STRING_ELT(s,j)==NA_STRING || !std::isfinite(ag)||!std::isfinite(bm)||ag>INT_MAX||bm>INT_MAX||ag< -INT_MAX||bm< -INT_MAX)return R_NilValue;
      if(j==0 || c[j]!=c[j-1])++v;
      visit[p]=v;cell[p]=c[j];species[p]=s[j];age[p]=static_cast<int>(ag);above[p]=requested[p]=static_cast<int>(bm);prescription[p]="";++p;
    }
  }
  return frame(List::create(_["visit"]=visit,_["cell_id"]=cell,_["species"]=species,_["age"]=age,_["above"]=above,_["requested"]=requested,_["prescription"]=prescription),n);
}

// [[Rcpp::export(rng = false)]]
List basefire_mortality_batch_274(List raw,IntegerVector ids,IntegerVector count,Function complex_tally) {
  int n=ids.size();if(count.size()!=n)stop("274: log length mismatch");NumericVector density(n);List species(n);
  for(int i=0;i<n;++i) {
    int k=ids[i];if(k<1 || k>raw.size())stop("274: invalid logged event");List e=raw[k-1];SEXP av=e.containsElementNamed("affected_cohorts")? static_cast<SEXP>(e["affected_cohorts"]):R_NilValue;
    if(!Rf_inherits(av,"data.frame")) {List z=complex_tally(av,count[i]);density[i]=as<double>(z[0]);species[i]=z[1];continue;}
    List a(av);SEXP b=a.containsElementNamed("biomass")?static_cast<SEXP>(a["biomass"]):R_NilValue;
    SEXP s=a.containsElementNamed("species_code")?static_cast<SEXP>(a["species_code"]):R_NilValue;
    if(Rf_length(b)==1 && Rf_length(s)==1 && TYPEOF(s)==STRSXP && no_attributes(s) && plain_numeric(b) && std::isfinite(num(b,0)) && STRING_ELT(s,0)!=NA_STRING) {
      density[i]=count[i]==0?0:num(b,0);
      Shield<SEXP> m(Rf_allocMatrix(TYPEOF(b),1,2));
      if(TYPEOF(b)==INTSXP) {INTEGER(m)[0]=1;INTEGER(m)[1]=INTEGER_ELT(b,0);} else {REAL(m)[0]=1;REAL(m)[1]=REAL_ELT(b,0);}
      Rf_setAttrib(m,R_DimNamesSymbol,List::create(s,CharacterVector::create("cohorts","density")));species[i]=m;
    } else if(Rf_length(b)==0 && Rf_length(s)==0 && count[i]==0 && a.containsElementNamed("species_code") && a.containsElementNamed("biomass")) {density[i]=0;species[i]=R_NilValue;}
    else {List z=complex_tally(a,count[i]);density[i]=as<double>(z[0]);species[i]=z[1];}
  }
  return List::create(_["density"]=density,_["species"]=species);
}
