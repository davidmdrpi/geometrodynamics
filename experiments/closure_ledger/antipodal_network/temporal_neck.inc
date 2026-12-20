// Included inside Neck<K>. Dormand-Prince 5(4) with the final derivative
// retained only on the same canonical state and the same angular rules.
void adaptive(int count,double tolerance,double bracket,double capFactor,double* rows,double* stats) {
    static constexpr double c[7]={0,1./5,3./10,4./5,8./9,1,1};
    static constexpr double a[7][7]={
        {},{1./5},{3./40,9./40},{44./45,-56./15,32./9},
        {19372./6561,-25360./2187,64448./6561,-212./729},
        {9017./3168,-355./33,46732./5247,49./176,-5103./18656},
        {35./384,0,500./1113,125./192,-2187./6784,11./84}};
    static constexpr double low[7]={5179./57600,0,7571./16695,393./640,
                                     -92097./339200,187./2100,1./40};
    State s(2*n+1),tmp=s;
    for(int i=0;i<=2*n;i++) s[i].q[0]=rest[i];
    std::array<State,7> k;
    for(auto& stage:k) stage.resize(s.size());
    double power[7]={};
    double time=0,work=0,cap=capFactor*dz,step=cap;
    double minStep=1,maxStep=0,maxError=0,maxWidth=0;
    int accepted=0,rejected=0,splits=0,switches=0;
    bool reusable=false;
    auto savedGuess=guess;
    auto savedSeeds=seeds;
    auto savedFlags=seeded;
    for(int output=0;output<count;) {
        double target=output*.01;
        const double remaining=target-time;
        const bool sample=remaining==0;
        const double h=std::min(step,remaining);
        if(!sample && h<1e-12) {
            failedTime=time; failedNode=-1; failedGap=h; throw Stop{8};
        }
        // No changes to s, work or level during a trial. Counters of
        // actual solve cost include rejected trials, physical minima do not.
        savedGuess=guess; savedSeeds=seeds; savedFlags=seeded;
        const double gap0=minGap, log0=lowestLog;
        auto restore=[&](){
            guess=savedGuess; seeds=savedSeeds; seeded=savedFlags;
            minGap=gap0; lowestLog=log0;
        };
        try {
            if(sample) {
                record(s,tmp,time,work,rows,output);
                double data[]={double(accepted),double(rejected),double(splits),
                    double(switches),accepted ? minStep : 0,maxStep,maxError,maxWidth};
                std::copy(data,data+8,stats+8*output);
                output++;
                continue;
            }
            if(!reusable) power[0]=rhs(s,k[0],time);
            reusable=true;
            double nextWork=work;
            for(int j=1;j<=6;j++) {
                tmp=s;
                nextWork=work;
                for(int l=0;l<j;l++) if(a[j][l]!=0) {
                    add(tmp,tmp,k[l],h*a[j][l]);
                    nextWork+=h*a[j][l]*power[l];
                }
                power[j]=rhs(tmp,k[j],time+h*c[j]);
            }
            // tmp is the fifth-order endpoint. Form just the difference
            // with the embedded fourth-order estimate, including source work.
            double ew=0;
            for(int j=0;j<7;j++) ew+=h*(a[6][j]-low[j])*power[j];
            double defect=std::abs(ew)/(dz+std::abs(nextWork));
            for(int i=0;i<=2*n;i++) for(int m=0;m<D;m++) {
                double dq=0,dp=0;
                for(int j=0;j<7;j++) {
                    double w=h*(a[6][j]-low[j]);
                    dq+=w*k[j][i].q[m]; dp+=w*k[j][i].p[m];
                }
                if(!std::isfinite(dq) || !std::isfinite(dp)) throw Stop{8};
                double scale=i<=n ? dz : db;
                defect=std::max(defect,std::abs(dq)/(scale+std::abs(tmp[i].q[m])));
                defect=std::max(defect,std::abs(dp)/(scale+std::abs(tmp[i].p[m])));
            }
            if(!std::isfinite(defect)) throw Stop{8};
            double ratio=defect/tolerance;
            step=std::min(cap,h*std::clamp(0.9*std::pow(std::max(ratio,1e-12),-0.2),0.2,4.));
            if(ratio>1) {
                restore(); rejected++;
                continue;
            }
            accepted++;
            minStep=std::min(minStep,h); maxStep=std::max(maxStep,h);
            maxError=std::max(maxError,ratio);
            s.swap(tmp); work=nextWork;
            time=(h==remaining) ? target : time+h;
            k[0].swap(k[6]); power[0]=power[6];
        } catch(Refine request) {
            restore();
            // At output or stage zero the trigger is already active.
            // For later stages approach the first detected switch from below.
            double width=failedTime==time ? 0 : h;
            if(width>bracket) {
                splits++; step=h/2;
                continue;
            }
            int i=request.node;
            double before=solve(s,i,guess[i]);
            level[i]++; updates++; switches++;
            double delta=reconstruct(s,i,guess[i])-before;
            jump+=delta; variation+=std::abs(delta);
            reusable=false;
            maxWidth=std::max(maxWidth,width);
        }
    }
}
