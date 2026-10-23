# GNU Octave playground

## Static aeroelastic equations

Edit the illustrative inputs in `run_static.m`, then run:

```sh
octave-cli --quiet run_static.m
```

The script prints baseline tip twist, tip deflection, integrated lift, torque, and divergence pressure/speed. When graphics are available it draws four comparison panels (twist and deflection for offsets, and twist and deflection for speeds), then waits for Enter. There is no lift plot.

Edit `e_values = [0, 0.05, 0.10, 0.15, 0.20]` and `speed_values = [20, 30, 40, 50, 60]` in `run_static.m`. These vectors accept any number of values. The offset sweep holds speed at `p.V`; the speed sweep holds offset at `p.e`. Curves use distinct line styles, colors, and sparse markers after the first four cases. Legends identify each value. Each case must remain below its own divergence pressure; the solver reports an error otherwise.

During an interactive session, the baseline is in `result`, offset cases are in `offset_results{j}`, and speed cases are in `speed_results{j}`. Each cell contains the complete solver output. For example, `offset_results{3}.theta` is the twist distribution for `e_values(3)`.

For calculations from another script, call `result = static_aeroelastic(p, y)` with your parameter struct and span stations. Omit `y` for 101 stations. Supply exactly one of `p.V` (speed) or `p.q` (dynamic pressure). `p.rho` is required in either case to convert pressure and speed. No symbolic or other add-on package is required.

Use SI units and radians: `b` is the root-to-tip cantilever length, `c` is chord, `e` is a signed offset in metres, `EI` and `GJ` are rigidities in N m², and `Clalpha` is per radian. If your offset is specified as a chord fraction, multiply it by `c` first. All properties and aerodynamic coefficients are assumed constant along the span. For the current experiment, bending uses `EI*h'''' = +L`, so positive lift gives positive deflection. Torsion still uses `GJ*theta'' = -M_EA`.

Corrections to the original derivation (which used `EI*h'''' = -L`):

- The root slope condition requires `C1 = -F1*sin(lambda*b)/(EI*lambda^3)`.
- The cubic term contributes `6*C3*b` to the tip second derivative, not `12*C3*b`. The final supplied `C2 = F1/(2*EI*lambda^2) + F0*b^2/(4*EI)` is nevertheless correct.
- The simplified cosine coefficient is `F1 = K0/(e*cos(lambda*b))`, including the missing `1/e`.

For the current positive-load bending equation, both `F0` and `F1` above change sign; the formulas for the integration constants retain their form.

`static_aeroelastic.m` evaluates the analytical twist and integrates the exact cantilever Green function for bending with adaptive quadrature. This is the same boundary-value solution without subtracting large `lambda^-4` terms near zero coupling. The zero-coupling limit and negative-coupling hyperbolic solution are included.

The solver returns `theta`, `theta_prime`, `theta_second`, `h`, `h_prime`, `h_second`, `h_third`, `h_fourth`, `L`, and `M_EA` at your stations. It also returns `total_lift`, `root_lift_moment` (the signed integral of `y*L`), `total_torque`, `q_div`, and `V_div`.

For positive `e*c*Clalpha`, the solver rejects pressures at or above the first divergence pressure and warns above 95% of it. The singular boundary-value operator at divergence can admit no solution or nonunique solutions depending on forcing; an infinite forced response is not universal. For nonpositive coupling, this model has no finite positive torsional divergence pressure and returns `Inf`. Large responses can invalidate the underlying small-angle, linear aerodynamic assumptions even below divergence.

Run the numerical checks with:

```sh
octave-cli --quiet --eval 'test_static_aeroelastic'
```

Start the complete tour from this directory:

```sh
octave-cli --quiet main.m
```

For interactive exploration, start `octave-cli`, then enter:

```octave
main
addpath('examples')
matrices_demo
numerics_demo
data_demo
plots_demo
```

The examples are functions with local variables, so they can be rerun independently. Edit their inputs and rerun to see what changes.

## Suggested experiments

1. **Matrices:** change `A` and `b` in `examples/matrices_demo.m`. Compare `*` with `.*`, try `A'` for transpose, and inspect `A(:, 1)` for its first column. Indexing starts at 1.
2. **Numerical methods:** change the root function, integration bounds, or decay rate in `examples/numerics_demo.m`. Function handles such as `@(x) x.^2` can be passed to solvers.
3. **Data:** change the observations or polynomial degree in `examples/data_demo.m`. It demonstrates statistics, structs, cells, CSV, and MATLAB-compatible MAT files. Temporary files are removed afterward.
4. **Signals and plots:** change the frequencies or amplitudes in `examples/plots_demo.m`. The FFT needs no extra package. Plotting runs when a graphics toolkit is available.
5. **Write a function:** add an `.m` file under `examples/`, using the same name for the function and file, then call it from the prompt.

## Plotting on this machine

The initial environment has Octave 11.3.0 but no available graphics toolkit and no installed add-on packages. The tour reports this and skips the figure while still computing the FFT.

Inspect your environment with:

```octave
version
available_graphics_toolkits()
pkg list
```

To enable figures, install a graphics backend supported by your Octave build (such as gnuplot), or use an Octave build with Qt graphics. Restart Octave and check `available_graphics_toolkits()` again. Run `main` from an interactive session to keep figures available for exploration.

## Useful commands

```octave
help eig               % Help for a specific function
help ode45
lookfor integration    % Find functions by topic
whos                   % Inspect workspace variables
pwd                    % Current directory
which matrices_demo    % Locate a function
doc                    % Full manual, if installed
```

Octave supports much MATLAB syntax. These examples also intentionally show Octave-specific syntax, including `endif`, `endfunction`, `*=`, and `unwind_protect`; adapt these when moving code to MATLAB.

aeroelastic codes description:<br/>
این دو فایل دو نقش متفاوت دارند: **`run_static.m` مسئول واردکردن داده‌ها، اجرای حالت‌های مختلف و نمایش نتایج است؛ `static_aeroelastic.m` محاسبات مهندسی را انجام می‌دهد.**

مدل، بال را یک تیر یک‌سرگیردار با خواص ثابت در طول دهانه فرض می‌کند. تحلیل استاتیکی است؛ یعنی تغییر شکل تعادلی را محاسبه می‌کند و ارتعاش یا تغییرات زمانی را بررسی نمی‌کند.

**۱. فایل [run_static.m](/Users/matin/projects/zara-matlab/run_static.m): تنظیم مسئله و اجرای آن**

ابتدای فایل مشخصات بال و جریان وارد می‌شوند. مثلاً:

```octave
p.b = 6;
p.c = 1.2;
p.e = 0.1;
```

می‌توانید `p` را مانند یک **برگه مشخصات مسئله** تصور کنید. عبارت `p.b` یعنی «مقدار `b` در این برگه».

معنی ورودی‌ها:

- `b`: فاصله ریشه تا نوک بخش یک‌سرگیردار، برحسب متر؛ در مدل نیم‌بال، همان نیم‌دهانه است.
- `c`: وتر بال، برحسب متر.
- `e`: فاصله علامت‌دارِ مؤثر در گشتاور برآ نسبت به محور الاستیک، برحسب متر؛ علامت آن جهت گشتاور را تعیین می‌کند.
- `EI`: سختی خمشی؛ بزرگ‌تر بودن آن معمولاً باعث خمش کمتر می‌شود.
- `GJ`: سختی پیچشی؛ بزرگ‌تر بودن آن معمولاً باعث پیچش کمتر می‌شود.
- `rho`: چگالی هوا.
- `V`: سرعت جریان.
- `Cl0`: ضریب برآ در زاویه حمله صفر.
- `Clalpha`: شیب منحنی برآ، برحسب یک بر رادیان.
- `Cm0`: ضریب گشتاور آیرودینامیکی ثابت.
- `alpha_rigid`: زاویه حمله بال پیش از تغییر شکل.

در این خط:

```octave
p.alpha_rigid = 2 * pi / 180;
```

زاویه دو درجه به رادیان تبدیل می‌شود. **محاسبات داخلی زاویه‌ها را برحسب رادیان انجام می‌دهند.**

متن بعد از `%` توضیح برای خواننده است و اجرا نمی‌شود.

سپس دو مجموعه مقدار تعریف شده‌اند:

```octave
e_values = [0, 0.05, 0.10, 0.15, 0.20];
speed_values = [20, 30, 40, 50, 60];
```

کروشه‌ها یک فهرست از اعداد می‌سازند. برنامه دو بررسی جدا انجام می‌دهد:

- پنج مقدار `e` با سرعت ثابت `p.V`.
- پنج مقدار سرعت با فاصله ثابت `p.e`.

بنابراین این بخش **۱۰ حالت** را بررسی می‌کند، نه تمام ۲۵ ترکیب ممکنِ سرعت و فاصله.

این دستور:

```octave
result = static_aeroelastic(p);
```

برگه مشخصات `p` را به حل‌کننده می‌فرستد و پاسخ را در `result` نگه می‌دارد. مثلاً:

```octave
result.theta
result.h
```

به‌ترتیب توزیع پیچش و خمش در طول بال هستند. عبارت:

```octave
result.theta(end)
```

آخرین مقدار پیچش، یعنی **پیچش نوک بال** را انتخاب می‌کند. دستورهای `fprintf` این نتایج را در ترمینال چاپ می‌کنند.

برای اجرای حالت‌های مختلف، از حلقه استفاده شده است:

```octave
for j = 1:numel(e_values)
    case_p = p;
    case_p.e = e_values(j);
    offset_results{j} = static_aeroelastic(case_p, result.y);
endfor
```

معنی ساده آن:

۱. یک نسخه از مشخصات اصلی بساز.  
۲. مقدار `e` را با عدد بعدی فهرست عوض کن.  
۳. مسئله را حل کن.  
۴. پاسخ را در خانه شماره `j` ذخیره کن.

`numel` تعداد اعضای فهرست را می‌شمارد. `offset_results` را می‌توانید مانند یک پوشه با چند برگه پاسخ تصور کنید. مثلاً:

```octave
offset_results{3}.h
```

توزیع خمش برای سومین مقدار `e` است. حلقه سرعت نیز همین کار را با `V` انجام می‌دهد.

در پایان، `plot_static_sweeps` چهار نمودار مقایسه‌ای را رسم می‌کند و `print` تصویر را ذخیره می‌کند.

در نسخه فعلی:

```octave
export_dpi = 640;
```

وضوح خروجی **۶۴۰ DPI** است؛ توضیح کنار آن هنوز به مقدار قبلیِ ۳۰۰ اشاره دارد. DPI فقط روی کیفیت تصویر اثر دارد و نتیجه محاسبات را تغییر نمی‌دهد.

آخرین دستور:

```octave
input('Press Enter to finish... ', 's');
```

منتظر فشردن Enter می‌ماند تا پنجره نمودار بلافاصله بسته نشود.

**۲. فایل [static_aeroelastic.m](/Users/matin/projects/zara-matlab/static_aeroelastic.m): حل مسئله مهندسی**

خط اول:

```octave
function r = static_aeroelastic(p, y)
```

یعنی تابع، مشخصات مسئله `p` و محل‌های محاسبه `y` را دریافت می‌کند و پاسخ را در `r` تحویل می‌دهد.

ابتدا برنامه بررسی می‌کند ورودی‌های ضروری وجود داشته باشند، اعداد معتبر باشند و طول، وتر، سختی‌ها و چگالی مثبت باشند. این کنترل‌ها جلوی محاسبه با ورودی اشتباه را می‌گیرند.

تابع می‌تواند **سرعت یا فشار دینامیکی** را دریافت کند. اگر سرعت داده شود، محاسبه می‌کند:

\[
q=\frac12\rho V^2.
\]

باید فقط یکی از `V` یا `q` را وارد کنید.

اگر محل‌های محاسبه را مشخص نکنید، دستور زیر اجرا می‌شود:

```octave
y = linspace(0, p.b, 101);
```

یعنی فاصله ریشه تا نوک به **۱۰۱ نقطه با فاصله یکسان** تقسیم می‌شود تا پیچش، خمش و بار در آن نقاط گزارش شوند. این نقاط، شبکه یک روش اجزای محدود نیستند؛ محل ارزیابی پاسخ‌اند.

سپس فشار واگرایی پیچشی محاسبه می‌شود:

\[
q_{\mathrm{div}}
=\frac{\pi^2GJ}{4b^2ecC_{l\alpha}}.
\]

این رابطه برای \(ecC_{l\alpha}>0\) استفاده می‌شود. اگر فشار به مقدار واگرایی برسد یا از آن عبور کند، برنامه متوقف می‌شود؛ چون حل موردنظر مربوط به شاخه استاتیکی پایدار است. بالاتر از ۹۵ درصد فشار واگرایی نیز هشدار می‌دهد.

برای کوپلینگ غیرمثبت، مقدار `Inf` برگردانده می‌شود؛ یعنی **در همین مدل، واگرایی پیچشی در فشار مثبت محدود پیش‌بینی نمی‌شود.**

برای محاسبه پیچش، برنامه تعریف می‌کند:

\[
\mu=\frac{eqcC_{l\alpha}}{GJ},
\qquad
f=\frac{K_0}{GJ}.
\]

در نتیجه معادله پیچش به شکل ساده زیر درمی‌آید:

\[
\theta''+\mu\theta=f.
\]

تابع کمکی `twist_value` این معادله را با شرایط مرزی

\[
\theta(0)=0,\qquad \theta'(b)=0
\]

حل می‌کند. سه حالت دارد:

- اگر \(\mu=0\): پاسخ چندجمله‌ای است.
- اگر \(\mu>0\): پاسخ با توابع سینوسی و کسینوسی محاسبه می‌شود.
- اگر \(\mu<0\): پاسخ از نوع توابع هذلولوی است؛ کد آن را با عبارت‌های نمایی محاسبه می‌کند تا از نظر عددی مناسب‌تر باشد.

علامت `'` در اینجا **مشتق نسبت به مکان \(y\)** است، نه زمان.

بعد از تعیین پیچش، برآ و گشتاور محاسبه می‌شوند:

\[
L(y)=qc\left[C_{l0}+C_{l\alpha}
\left(\alpha_{\rm rigid}+\theta(y)\right)\right],
\]

\[
M_{EA}(y)=qc^2C_{m0}+eL(y).
\]

بنابراین پیچش، زاویه حمله مؤثر را تغییر می‌دهد و در نتیجه برآ نیز در طول بال تغییر می‌کند. `L` بار بر واحد طول، برحسب نیوتن بر متر است.

عبارت‌هایی مانند:

```octave
twist = @(s) ...
lift = @(s) ...
```

یک «فرمول قابل استفاده در هر محل» می‌سازند؛ مثلاً `lift(s)` یعنی مقدار برآ در محل `s`.

برای خمش، طبق انتخاب فعلی شما، معادله این است:

\[
EIh''''=+L(y).
\]

برنامه خمش را از جمع اثر بارهای تمام قسمت‌های بال به دست می‌آورد. برای هر نقطه، سهم بارهای سمت ریشه و سمت نوک جداگانه انتگرال گرفته می‌شود. این همان استفاده از **تابع تأثیر تیر یک‌سرگیردار** است و شرایط زیر را در خود دارد:

\[
h(0)=h'(0)=0,\qquad h''(b)=h'''(b)=0.
\]

پس لازم نیست در این روش ثابت‌های \(C_0\) تا \(C_3\) جداگانه محاسبه شوند.

تابع `quadgk` انتگرال‌ها را عددی محاسبه می‌کند و برای رسیدن به دقت خواسته‌شده، نقاط محاسبه را تنظیم می‌کند.

خروجی‌های خمشی عبارت‌اند از:

- `h`: جابه‌جایی خمشی.
- `h_prime`: شیب خط خمش.
- `h_second`: مشتق دوم، مرتبط با انحنا و لنگر خمشی.
- `h_third`: مشتق سوم، مرتبط با نیروی برشی.
- `h_fourth`: مشتق چهارم که در معادله بارگذاری ظاهر می‌شود.

در پایان نیز بارهای توزیع‌شده جمع می‌شوند:

\[
\texttt{total\_lift}=\int_0^b L(y)\,dy,
\]

\[
\texttt{root\_lift\_moment}=\int_0^b yL(y)\,dy,
\qquad
\texttt{total\_torque}=\int_0^b M_{EA}(y)\,dy.
\]

این کمیت‌ها برای همان بخش یک‌سرگیردارِ مدل‌شده محاسبه می‌شوند. تمام پاسخ‌ها در `r` قرار می‌گیرند و به فایل اجرا برگردانده می‌شوند.
