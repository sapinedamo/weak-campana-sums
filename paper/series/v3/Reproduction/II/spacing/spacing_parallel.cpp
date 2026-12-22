// Extended exact test for Paper II. g++ -O3 -std=c++17 -fopenmp spacing_parallel.cpp -o spacing_parallel
// The enumeration includes the unit. All tests use unsigned 128-bit arithmetic.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using u128 = unsigned __int128;
using u64 = std::uint64_t;
using std::vector;
constexpr unsigned LIM=1u<<19;
static vector<unsigned> primes;
struct Screen{
    unsigned mod;
    vector<unsigned short> possible;
    explicit Screen(unsigned m) : mod(m), possible(m,0){
        for(unsigned i=0;i<m;++i){
            unsigned v=1;
            for(int e=1;e<=8;++e){
                v=v*i%m;
                if(e>=4)possible[v]|=1u<<e;
            }
        }
    }
};
static vector<Screen> filters;
// Parallel replay. If p is odd, p divides n iff (n * p^{-1} mod 2^128)
// is at most floor((2^128-1)/p). In that case this residue is the quotient.
struct Div {u128 inv,maxq;Div(unsigned p):inv(1),maxq((~u128(0))/p){
    for(int j=0;j<7;j++) inv*=2-p*inv;
    assert(p*inv==1);
}};
static vector<Div> divisors;
static bool full(u128 value,int k){
    if(!(value&1)){
        int e=0;do {value>>=1;++e;} while(!(value&1));
        if(e<k)return false;
    }
    for(const auto &d:divisors) {
        u128 q=value*d.inv;
        if(q>d.maxq)continue;
        int e=0;
        do {value=q; q=value*d.inv; ++e;}while(q<=d.maxq);
        if(e<k)return false;
        if(value==1)return true;
    }
    // For k>=4, the remaining integer must be an exact e-th power, k<=e<=8.
    unsigned mask=512u-(1u<<k);
    for(const auto &s:filters){
        mask &= s.possible[value%s.mod];
        if(!mask)return false;
    }
    for(int e=k;e<=8;++e)if((mask>>e)&1){
        u64 lo=1,hi=1ull<<((109+e-1)/e);
        while(lo<=hi){
            u64 mid=(lo+hi)/2;
            u128 v=1;
            for(int j=0;j<e;++j)v*=mid;
            if(v==value)return true;
            if(v>value)hi=mid-1;
            else lo=mid+1;
        }
    }
    return false;
}
struct Case {
    int k,l,b,d,D;
    u128 limit; std::array<u128,130> minimum{};
    u64 count=0, high_tests=0,low_tests=0,hits=0;
    Case(int K,int L,int B,int E,int H):k(K),l(L),b(B),d(E),D(H),limit((u128(1)<<b)-1){
        if(d==50){
            minimum[1]=(u128(0ull)<<64)+1ull;
            minimum[2]=(u128(0ull)<<64)+104032ull;
            minimum[3]=(u128(0ull)<<64)+89540788ull;
            minimum[4]=(u128(0ull)<<64)+10822639410ull;
            minimum[5]=(u128(0ull)<<64)+446169698824ull;
            minimum[6]=(u128(0ull)<<64)+9315099675556ull;
            minimum[7]=(u128(0ull)<<64)+121609452594138ull;
            minimum[8]=(u128(0ull)<<64)+1125899906842624ull;
            minimum[9]=(u128(0ull)<<64)+8017552713427562ull;
            minimum[10]=(u128(0ull)<<64)+46415888336127789ull;
            minimum[11]=(u128(0ull)<<64)+227271381898884107ull;
            minimum[12]=(u128(0ull)<<64)+969067660847712662ull;
            minimum[13]=(u128(0ull)<<64)+3678938589455562007ull;
            minimum[14]=(u128(0ull)<<64)+12651264277034525727ull;
            minimum[15]=(u128(2ull)<<64)+3056898261438836341ull;
            minimum[16]=(u128(6ull)<<64)+6449059349721456813ull;
            minimum[17]=(u128(17ull)<<64)+8128286457984094584ull;
            minimum[18]=(u128(45ull)<<64)+3977881814688258905ull;
            minimum[19]=(u128(111ull)<<64)+6220233940680182722ull;
            minimum[20]=(u128(261ull)<<64)+14133562659734560152ull;
            minimum[21]=(u128(590ull)<<64)+5427208522486724426ull;
            minimum[22]=(u128(1281ull)<<64)+13198002893927399298ull;
            minimum[23]=(u128(2688ull)<<64)+13125590375525913119ull;
            minimum[24]=(u128(5465ull)<<64)+2508490950992898554ull;
            minimum[25]=(u128(10791ull)<<64)+8584849285433931421ull;
            minimum[26]=(u128(20747ull)<<64)+12428588625626730011ull;
            minimum[27]=(u128(38917ull)<<64)+6048575297968530377ull;
            minimum[28]=(u128(71347ull)<<64)+15404808086165732483ull;
            minimum[29]=(u128(128050ull)<<64)+3587986918619862705ull;
            minimum[30]=(u128(225303ull)<<64)+8436719040813849761ull;
            minimum[31]=(u128(389142ull)<<64)+6635469661844892018ull;
            minimum[32]=(u128(660561ull)<<64)+8991077413992656598ull;
            minimum[33]=(u128(1103178ull)<<64)+16388493890463282586ull;
            minimum[34]=(u128(1814382ull)<<64)+12805457780724884880ull;
            minimum[35]=(u128(2941356ull)<<64)+11476406119769828125ull;
            minimum[36]=(u128(4703869ull)<<64)+14366279316777060591ull;
            minimum[37]=(u128(7426354ull)<<64)+9859342802034900210ull;
            minimum[38]=(u128(11582622ull)<<64)+2190868674740800288ull;
            minimum[39]=(u128(17857626ull)<<64)+3671556705422380970ull;
            minimum[40]=(u128(27232037ull)<<64)+5197136732650872024ull;
            minimum[41]=(u128(41097104ull)<<64)+5967714707516004631ull;
            minimum[42]=(u128(61409437ull)<<64)+4354553767735978095ull;
            minimum[43]=(u128(90898043ull)<<64)+15582537413176656029ull;
            minimum[44]=(u128(133339314ull)<<64)+14109511000972517426ull;
            minimum[45]=(u128(193919808ull)<<64)+10456502136418124557ull;
            minimum[46]=(u128(279711811ull)<<64)+5063254464547234217ull;
            minimum[47]=(u128(400292920ull)<<64)+16685869431105982620ull;
            minimum[48]=(u128(568548564ull)<<64)+3354691913644058712ull;
            minimum[49]=(u128(801705650ull)<<64)+12248909848784019230ull;
            minimum[50]=(u128(1122656813ull)<<64)+7560437138467239003ull;
            minimum[51]=(u128(1561648227ull)<<64)+596854724145164149ull;
            minimum[52]=(u128(2158420239ull)<<64)+11689729044563297098ull;
            minimum[53]=(u128(2964909471ull)<<64)+17242832011763210925ull;
            minimum[54]=(u128(4048644160ull)<<64)+14559929564565482795ull;
            minimum[55]=(u128(5496991968ull)<<64)+4202922273608513749ull;
            minimum[56]=(u128(7422451940ull)<<64)+10333399636370368755ull;
            minimum[57]=(u128(9969220580ull)<<64)+13126303119573613819ull;
            minimum[58]=(u128(13321306994ull)<<64)+4802506982730222164ull;
            minimum[59]=(u128(17712524808ull)<<64)+12130772164115976932ull;
            minimum[60]=(u128(23438750201ull)<<64)+15031986870354078675ull;
            minimum[61]=(u128(30872907213ull)<<64)+16919933803392855300ull;
            minimum[62]=(u128(40483225021ull)<<64)+3791293530321673424ull;
            minimum[63]=(u128(52855408668ull)<<64)+14645251977863903529ull;
            minimum[64]=(u128(68719476736ull)<<64)+0ull;
            minimum[65]=(u128(88982148605ull)<<64)+4096763201885171344ull;
            minimum[66]=(u128(114765812727ull)<<64)+3112753838204922992ull;
            minimum[67]=(u128(147455278087ull)<<64)+11930181380986470501ull;
            minimum[68]=(u128(188753706839ull)<<64)+1582136642117120574ull;
            minimum[69]=(u128(240749349934ull)<<64)+2029922691306988055ull;
            minimum[70]=(u128(305994963104ull)<<64)+3445851328462848541ull;
            minimum[71]=(u128(387602071555ull)<<64)+6246299233292384054ull;
            minimum[72]=(u128(489352582606ull)<<64)+12224169859496483648ull;
            minimum[73]=(u128(615830620923ull)<<64)+10641684286736013837ull;
            minimum[74]=(u128(772577886228ull)<<64)+13183547156129117899ull;
            minimum[75]=(u128(966276314167ull)<<64)+15942088768027780438ull;
            minimum[76]=(u128(1204962363695ull)<<64)+9455552171007913003ull;
            minimum[77]=(u128(1498277865871ull)<<64)+10494025883694834392ull;
            minimum[78]=(u128(1857763056943ull)<<64)+6527926022160691089ull;
            minimum[79]=(u128(2297198191363ull)<<64)+349152558573798703ull;
            minimum[80]=(u128(2833000997078ull)<<64)+2068192673926605864ull;
            minimum[81]=(u128(3484688205990ull)<<64)+18048245590793452309ull;
            minimum[82]=(u128(4275410477776ull)<<64)+1231810086027181566ull;
            minimum[83]=(u128(5232571247113ull)<<64)+4447583282297692692ull;
            minimum[84]=(u128(6388541375728ull)<<64)+13269802866963523455ull;
            minimum[85]=(u128(7781482995448ull)<<64)+13749390022993469532ull;
            minimum[86]=(u128(9456297601989ull)<<64)+3445187682575657744ull;
            minimum[87]=(u128(11465715317948ull)<<64)+7303953496796332956ull;
            minimum[88]=(u128(13871544305351ull)<<64)+14999647012634785001ull;
            minimum[89]=(u128(16746101592513ull)<<64)+9313896888581830823ull;
            minimum[90]=(u128(20173849107922ull)<<64)+1166873574045510334ull;
            minimum[91]=(u128(24253261508017ull)<<64)+153530348160403443ull;
            minimum[92]=(u128(29098955470604ull)<<64)+15110790462251686662ull;
            minimum[93]=(u128(34844113527717ull)<<64)+13882383701675437799ull;
            minimum[94]=(u128(41643239259458ull)<<64)+7456793848168274968ull;
        }
        if(d==40){
            minimum[1]=(u128(0ull)<<64)+1ull;
            minimum[2]=(u128(0ull)<<64)+10322ull;
            minimum[3]=(u128(0ull)<<64)+2299412ull;
            minimum[4]=(u128(0ull)<<64)+106528682ull;
            minimum[5]=(u128(0ull)<<64)+2087372982ull;
            minimum[6]=(u128(0ull)<<64)+23732856054ull;
            minimum[7]=(u128(0ull)<<64)+185342009276ull;
            minimum[8]=(u128(0ull)<<64)+1099511627776ull;
            minimum[9]=(u128(0ull)<<64)+5287293989876ull;
            minimum[10]=(u128(0ull)<<64)+21544346900319ull;
            minimum[11]=(u128(0ull)<<64)+76777824480559ull;
            minimum[12]=(u128(0ull)<<64)+244953292107715ull;
            minimum[13]=(u128(0ull)<<64)+712160744177487ull;
            minimum[14]=(u128(0ull)<<64)+1912965520720072ull;
            minimum[15]=(u128(0ull)<<64)+4799729776590306ull;
            minimum[16]=(u128(0ull)<<64)+11348359941645590ull;
            minimum[17]=(u128(0ull)<<64)+25467459159248994ull;
            minimum[18]=(u128(0ull)<<64)+54571605973621927ull;
            minimum[19]=(u128(0ull)<<64)+112214250404363418ull;
            minimum[20]=(u128(0ull)<<64)+222365091151454747ull;
            minimum[21]=(u128(0ull)<<64)+426177577527533518ull;
            minimum[22]=(u128(0ull)<<64)+792444905293324483ull;
            minimum[23]=(u128(0ull)<<64)+1433412366355632052ull;
            minimum[24]=(u128(0ull)<<64)+2528229859062233288ull;
            minimum[25]=(u128(0ull)<<64)+4357125965077975490ull;
            minimum[26]=(u128(0ull)<<64)+7350405631983720678ull;
            minimum[27]=(u128(0ull)<<64)+12157665459056928801ull;
            minimum[28]=(u128(1ull)<<64)+1297495765754492752ull;
            minimum[29]=(u128(1ull)<<64)+13077158163228481849ull;
            minimum[30]=(u128(2ull)<<64)+12645834358479638071ull;
            minimum[31]=(u128(4ull)<<64)+2917831222826744173ull;
            minimum[32]=(u128(6ull)<<64)+6449059349721456813ull;
            minimum[33]=(u128(9ull)<<64)+10523128305722994601ull;
            minimum[34]=(u128(14ull)<<64)+4602187698031195411ull;
            minimum[35]=(u128(20ull)<<64)+17943021076894612591ull;
            minimum[36]=(u128(30ull)<<64)+9846134228399140319ull;
            minimum[37]=(u128(43ull)<<64)+18416696151768086390ull;
            minimum[38]=(u128(62ull)<<64)+14495807358127117713ull;
            minimum[39]=(u128(88ull)<<64)+14237241666846314033ull;
            minimum[40]=(u128(124ull)<<64)+7694599835969804171ull;
            minimum[41]=(u128(172ull)<<64)+17116485856136095187ull;
            minimum[42]=(u128(238ull)<<64)+8370137194944183001ull;
            minimum[43]=(u128(326ull)<<64)+6124632213356870920ull;
            minimum[44]=(u128(443ull)<<64)+7132771110452025058ull;
            minimum[45]=(u128(598ull)<<64)+5401665132024448742ull;
            minimum[46]=(u128(802ull)<<64)+351952695407463623ull;
            minimum[47]=(u128(1068ull)<<64)+6675492355906726508ull;
            minimum[48]=(u128(1414ull)<<64)+10855070550552602729ull;
            minimum[49]=(u128(1862ull)<<64)+3822937035614856745ull;
            minimum[50]=(u128(2437ull)<<64)+16372322257354520644ull;
            minimum[51]=(u128(3174ull)<<64)+10206894213172787274ull;
            minimum[52]=(u128(4112ull)<<64)+12533326875674877616ull;
            minimum[53]=(u128(5301ull)<<64)+15177321036749153211ull;
            minimum[54]=(u128(6802ull)<<64)+7833983046319761011ull;
            minimum[55]=(u128(8687ull)<<64)+17090652485386581719ull;
            minimum[56]=(u128(11047ull)<<64)+4512531519783835771ull;
            minimum[57]=(u128(13987ull)<<64)+12146627634105034360ull;
            minimum[58]=(u128(17638ull)<<64)+3136629685482347004ull;
            minimum[59]=(u128(22153ull)<<64)+7419703022406931404ull;
            minimum[60]=(u128(27718ull)<<64)+2031509380768370580ull;
            minimum[61]=(u128(34552ull)<<64)+7171643035601206214ull;
            minimum[62]=(u128(42917ull)<<64)+12361856702841458895ull;
            minimum[63]=(u128(53123ull)<<64)+11306286189554580609ull;
            minimum[64]=(u128(65536ull)<<64)+0ull;
            minimum[65]=(u128(80585ull)<<64)+14224902730819217271ull;
            minimum[66]=(u128(98779ull)<<64)+6123614383075969560ull;
            minimum[67]=(u128(120710ull)<<64)+5453243219840528688ull;
            minimum[68]=(u128(147072ull)<<64)+15296142231872816341ull;
            minimum[69]=(u128(178676ull)<<64)+14667082083238225954ull;
            minimum[70]=(u128(216464ull)<<64)+16533862209386797340ull;
            minimum[71]=(u128(261532ull)<<64)+1023308469412800282ull;
            minimum[72]=(u128(315147ull)<<64)+5166741018014266139ull;
            minimum[73]=(u128(378778ull)<<64)+5349949959506894540ull;
            minimum[74]=(u128(454119ull)<<64)+3878594777894774531ull;
            minimum[75]=(u128(543121ull)<<64)+12167457123976458058ull;
            minimum[76]=(u128(648029ull)<<64)+11004424013216616309ull;
            minimum[77]=(u128(771418ull)<<64)+5837176108365204489ull;
            minimum[78]=(u128(916238ull)<<64)+531663180227372742ull;
            minimum[79]=(u128(1085862ull)<<64)+8896506630522179321ull;
            minimum[80]=(u128(1284143ull)<<64)+2654694779981686092ull;
            minimum[81]=(u128(1515469ull)<<64)+8940733903310643034ull;
            minimum[82]=(u128(1784835ull)<<64)+17858361532340529779ull;
            minimum[83]=(u128(2097916ull)<<64)+7189616280407960936ull;
            minimum[84]=(u128(2461146ull)<<64)+4947860560084577971ull;
            minimum[85]=(u128(2881814ull)<<64)+837647098585259698ull;
            minimum[86]=(u128(3368161ull)<<64)+16868199208364236761ull;
            minimum[87]=(u128(3929497ull)<<64)+2927904494787066508ull;
            minimum[88]=(u128(4576314ull)<<64)+17612784376823582509ull;
            minimum[89]=(u128(5320433ull)<<64)+12262407304863865757ull;
            minimum[90]=(u128(6175143ull)<<64)+13342291376138819957ull;
            minimum[91]=(u128(7155371ull)<<64)+5663553754929232365ull;
            minimum[92]=(u128(8277858ull)<<64)+1156789748308096098ull;
            minimum[93]=(u128(9561358ull)<<64)+4890016555040010924ull;
            minimum[94]=(u128(11026854ull)<<64)+16138294778338511660ull;
            minimum[95]=(u128(12697796ull)<<64)+1352936113894406873ull;
            minimum[96]=(u128(14600353ull)<<64)+17757626210635635162ull;
            minimum[97]=(u128(16763707ull)<<64)+4410674137257381560ull;
            minimum[98]=(u128(19220349ull)<<64)+14274648831386710666ull;
            minimum[99]=(u128(22006427ull)<<64)+3086005114853097483ull;
            minimum[100]=(u128(25162103ull)<<64)+8963958559395399188ull;
            minimum[101]=(u128(28731960ull)<<64)+9918488694136854118ull;
            minimum[102]=(u128(32765432ull)<<64)+3697478504838149252ull;
            minimum[103]=(u128(37317276ull)<<64)+8925690294836941334ull;
            minimum[104]=(u128(42448088ull)<<64)+3314453992929265057ull;
            minimum[105]=(u128(48224855ull)<<64)+2595983830734137816ull;
            minimum[106]=(u128(54721561ull)<<64)+7812281622835743405ull;
            minimum[107]=(u128(62019840ull)<<64)+13540338453945378654ull;
            minimum[108]=(u128(70209683ull)<<64)+15364082693215248264ull;
            minimum[109]=(u128(79390203ull)<<64)+14435416545369230435ull;
            minimum[110]=(u128(89670463ull)<<64)+2928893462947559386ull;
            minimum[111]=(u128(101170367ull)<<64)+11063620513099410576ull;
            minimum[112]=(u128(114021630ull)<<64)+6089086484455278693ull;
            minimum[113]=(u128(128368812ull)<<64)+10597062924214950440ull;
            minimum[114]=(u128(144370445ull)<<64)+1236673147766801516ull;
        }
        assert(minimum[D]>=limit+1);
    }
    void search(u128 C,size_t first){
        all.push_back(C);
        u128 cap=limit/C;
        for(size_t i=first;i<primes.size();++i){
            unsigned p=primes[i];
            u128 v=1; for(int j=0;j<l;j++)v*=p;
            if(v>cap)break;
            do {
                search(C*v,i+1);
                if(v>cap/p)break;
                v*=p;
            } while(v<=cap);
        }
    }
    vector<u128> all;
    void run(){
        search(1,0);
        count=all.size();
        u64 low_new=0,high_new=0,hit_new=0;
        #pragma omp parallel for schedule(dynamic,4096) reduction(+:low_new,high_new,hit_new)
        for(size_t j=0;j<all.size();++j){
          u128 C=all[j];

        for(int gap=1;gap<=D;++gap){
            if(C+gap<minimum[gap])break;
            for(int s:{-1,1}){
                if(s<0 && C<=unsigned(gap))continue;
                u128 A=s<0 ? C-gap:C+gap;
                auto X=std::max(A,C);
                if(X>limit || X<minimum[gap])continue;
                if(X < (u128(1)<<34))++low_new;
                else ++high_new;
                if(full(A,k))++hit_new;
            }
        }

        }
        hits=hit_new; low_tests=low_new; high_tests=high_new;
        std::cout<<"k="<<k<<" l="<<l<<" b="<<b<<" d="<<d<<" C="<<count
                 <<" X<2^34="<<low_tests<<" X>=2^34="<<high_tests<<" hits="<<hits<<std::endl;
        if(hits) std::exit(1);
    }
};
int main(){
    vector<bool> composite(LIM,false);
    for(unsigned p=2;p<LIM;p++)if(!composite[p]){
        primes.push_back(p);
        if(p<=LIM/p)for(unsigned j=p*p;j<LIM;j+=p)composite[j]=true;
    }
    for(unsigned m:{3361,2521,4201,5881,7561,13441,14281,15121,18481})filters.emplace_back(m);
    for(unsigned p:primes)if(p>2 && p<=8192)divisors.emplace_back(p);
    Case(4,6,109,50,94).run();
    Case(5,5,91,40,114).run();
}
