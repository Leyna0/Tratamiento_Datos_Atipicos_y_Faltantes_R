# Universidad Indoamérica | Ciencia de Datos | Leyna Pérez
# Ejecutar desde la carpeta Practica_R: Rscript practica.R
paquetes <- c('data.table','naniar','VIM','mice','ggplot2')
faltan <- paquetes[!vapply(paquetes, requireNamespace, logical(1), quietly=TRUE)]
if(length(faltan)) install.packages(faltan, repos='https://cloud.r-project.org')
invisible(lapply(paquetes, library, character.only=TRUE))
for(d in c('datos','resultados','figuras')) dir.create(d,showWarnings=FALSE)
set.seed(42)
options(scipen=999)
# Funciones compartidas
exportar <- function(x,nombre) fwrite(as.data.table(x), file.path('resultados',paste0(nombre,'.csv')))
grafico <- function(p,nombre) ggsave(file.path('figuras',paste0(nombre,'.png')),p,width=8,height=4.5,dpi=160,bg='white')
resumen <- function(x) c(n=sum(!is.na(x)),media=mean(x,na.rm=TRUE),mediana=median(x,na.rm=TRUE),sd=sd(x,na.rm=TRUE))
# A1. Diagnóstico
n <- 100000L
lab <- data.table(ID=seq_len(n), Edad=sample(c(18:65,NA),n,TRUE,c(rep(.98/48,48),.02)),
 Ingresos=sample(c(seq(450,5000,50),NA),n,TRUE,c(rep(.95/92,92),.05)),
 Score_Credito=sample(c(300:850,NA),n,TRUE,c(rep(.90/551,551),.10)))
exportar(miss_var_summary(lab),'A1_faltantes')
grafico(vis_miss(lab[sample(.N,1000)]),'A1_faltantes')
# A2. IQR y winsorización; seleccionar exactamente 50 ingresos observados
lab[sample(which(!is.na(Ingresos)),50),Ingresos:=Ingresos*100]
get_iqr_bounds <- function(x) { q <- quantile(x,c(.25,.75),na.rm=TRUE); i <- diff(q); c(inferior=unname(q[1]-1.5*i),superior=unname(q[2]+1.5*i)) }
b <- get_iqr_bounds(lab$Ingresos)
lab[,Ingresos_Clean:=pmin(pmax(Ingresos,b[1]),b[2])]
exportar(cbind(data.table(metodo=c('Original','Winsorizado')),as.data.table(rbind(resumen(lab$Ingresos),resumen(lab$Ingresos_Clean)))),'A2_comparacion')
exportar(data.table(inferior=b[1],superior=b[2],atipicos=sum(lab$Ingresos<b[1]|lab$Ingresos>b[2],na.rm=TRUE)),'A2_limites')
# A3. Evitar ID y duplicación de ingresos como predictores
s <- as.data.frame(lab[sample(.N,2000),.(Edad,Ingresos_Clean,Score_Credito)])
kn <- VIM::kNN(s,variable=c('Ingresos_Clean','Score_Credito'),k=5,imp_var=FALSE)
mi <- mice::mice(s,m=1,method='pmm',seed=123,printFlag=FALSE)
cm <- mice::complete(mi,1)
exportar(data.table(metodo=c('Observado','kNN','MICE'),media=c(mean(s$Ingresos_Clean,na.rm=TRUE),mean(kn$Ingresos_Clean),mean(cm$Ingresos_Clean))), 'A3_promedios')
# B. Datos sintéticos de sensores: un registro por minuto, 100000 registros
# El archivo se genera solo si no existe. No representa mediciones reales.
set.seed(2026)
archivo <- 'datos/sensores.csv'
if(!file.exists(archivo)) {
 n <- 100000L; minuto <- seq_len(n)-1L; hora <- (minuto %% 1440)/60
 t <- 15+5*sin(2*pi*(hora-8)/24)+rnorm(n,0,1.4)
 h <- pmin(100,pmax(15,78-1.8*(t-15)+rnorm(n,0,5)))
 pm <- pmax(1,20+.45*(h-65)+.8*(t-15)+rnorm(n,0,4))
 co <- pmax(350,420+3*pm+rnorm(n,0,18))
 # La ausencia PM2.5 depende de temperatura observada (MAR por construcción).
 d <- data.table(Fecha=as.POSIXct('2026-01-01',tz='UTC')+60*minuto,Temperatura=t,Humedad=h,PM2.5=pm,CO2=co)
 d[sample(.N,350),PM2.5:=PM2.5+runif(.N,100,250)]
 d[runif(.N)<plogis(-2.7+.24*(Temperatura-15)),PM2.5:=NA_real_]
 d[runif(.N)<.05,Humedad:=NA_real_]; d[runif(.N)<.04,CO2:=NA_real_]
 fwrite(d,archivo)
}
d <- fread(archivo); vars <- c('Temperatura','Humedad','PM2.5','CO2')
stopifnot(all(vars %in% names(d)),all(vapply(d[,..vars],is.numeric,logical(1))))
exportar(miss_var_summary(d[,..vars]),'B1_faltantes')
grafico(vis_miss(d[sample(.N,min(.N,1000)),..vars]),'B1_mapa')
grafico(gg_miss_var(d[,..vars],show_pct=TRUE),'B1_porcentaje')
# Little MCAR: prueba global en muestra aleatoria de hasta 5000.
set.seed(24)
mc <- naniar::mcar_test(as.data.frame(d[sample(.N,min(.N,5000)),..vars]))
exportar(mc,'B1_Little')
# Asociación de ausencia PM2.5 con temperatura (modelo logístico).
a <- d[!is.na(Temperatura),.(ausente=as.integer(is.na(PM2.5)),Temperatura)]
fit <- glm(ausente~Temperatura,data=a,family=binomial())
coefs <- as.data.table(coef(summary(fit)),keep.rownames='termino')
exportar(coefs,'B1_logistica')
# B2. MAD sin escalado para no aplicar dos veces la constante 0.67449.
x <- d$PM2.5; centro <- median(x,na.rm=TRUE); mad0 <- mad(x,constant=1,na.rm=TRUE)
stopifnot(is.finite(mad0),mad0>0)
z <- .67448975*(x-centro)/mad0; flag <- !is.na(z)&abs(z)>3.5
lim <- centro+c(-1,1)*3.5*mad0/.67448975
# Conservar NA; eliminar exclusivamente filas marcadas.
limpio <- copy(d); limpio[,PM2.5:=pmin(pmax(PM2.5,lim[1]),lim[2])]
comparacion <- rbindlist(lapply(list(Original=x,Eliminacion=x[!flag],Winsorizacion=limpio$PM2.5),function(v) as.list(resumen(v))),idcol='metodo')
exportar(comparacion,'B2_metricas')
exportar(data.table(mediana=centro,MAD=mad0,inferior=lim[1],superior=lim[2],atipicos=sum(flag),filas_original=nrow(d),filas_eliminacion=sum(!flag),filas_winsor=nrow(limpio)),'B2_limites')
plotdata <- rbindlist(list(data.table(metodo='Original',PM2.5=x),data.table(metodo='Eliminacion',PM2.5=x[!flag]),data.table(metodo='Winsorizacion',PM2.5=limpio$PM2.5)))
grafico(ggplot(plotdata,aes(metodo,PM2.5,fill=metodo))+geom_boxplot(na.rm=TRUE)+theme_minimal()+labs(x=NULL,y='PM2.5 (ug/m3)')+theme(legend.position='none'),'B2_boxplot')
long <- melt(comparacion,id.vars='metodo',measure.vars=c('media','mediana'))
grafico(ggplot(long,aes(metodo,value,fill=variable))+geom_col(position='dodge')+theme_minimal()+labs(x=NULL,y='PM2.5 (ug/m3)',fill='Metrica'),'B2_tendencia')
# B3. MICE PMM en muestra aleatoria: cinco imputaciones, cinco iteraciones.
# Se conserva la temperatura como predictor; se excluyen Fecha e identificadores.
set.seed(123)
s <- as.data.frame(limpio[sample(.N,min(.N,5000)),..vars])
imp <- mice::mice(s,m=5,maxit=5,method='pmm',seed=123,printFlag=FALSE)
completo <- mice::complete(imp,1)
stopifnot(!anyNA(completo))
fwrite(completo,'resultados/B3_muestra_imputada.csv')
exportar(miss_var_summary(completo),'B3_faltantes_finales')
grafico(vis_miss(completo),'B3_mapa_final')
# Validación: ocultar 10% de PM2.5 observada, conservar verdad fuera del modelo.
set.seed(321)
obs <- which(!is.na(s$PM2.5)); idx <- sample(obs,max(1L,floor(.1*length(obs))))
verdad <- s$PM2.5[idx]; valid <- s; valid$PM2.5[idx] <- NA_real_
valimp <- mice::mice(valid,m=5,maxit=5,method='pmm',seed=321,printFlag=FALSE)
pred <- sapply(seq_len(5),function(i) mice::complete(valimp,i)$PM2.5[idx])
rmse <- function(y,p) sqrt(mean((y-p)^2))
base <- rep(median(valid$PM2.5,na.rm=TRUE),length(idx))
metricas <- data.table(metodo=c(paste0('MICE_',1:5),'MICE_promedio','Mediana'),RMSE=c(apply(pred,2,function(p) rmse(verdad,p)),rmse(verdad,rowMeans(pred)),rmse(verdad,base)),n=length(idx))
exportar(metricas,'B3_RMSE')
exportar(data.table(fila=idx,real=verdad,prediccion=rowMeans(pred)),'B3_validacion')
grafico(ggplot(metricas,aes(metodo,RMSE))+geom_col(fill='#176B87')+coord_flip()+theme_minimal()+labs(x=NULL,y='RMSE (ug/m3)'),'B3_RMSE')
grafico(ggplot(data.frame(real=verdad,predicho=rowMeans(pred)),aes(real,predicho))+geom_point(alpha=.4)+geom_abline(slope=1,intercept=0,linetype=2)+theme_minimal(),'B3_prediccion')
# Reto adicional de las diapositivas: 500000 transacciones simuladas.
set.seed(500)
n <- 500000L; fin <- data.table(Edad=sample(18:65,n,TRUE),Ingresos=round(rlnorm(n,7.5,.4),2))
fin[,Monto:=round(Ingresos*runif(.N,.02,.3),2)]
fin[sample(.N,250),Monto:=Monto*100]; fin[sample(.N,10000),Edad:=NA_integer_]; fin[sample(.N,25000),Ingresos:=NA_real_]
grafico(vis_miss(fin[sample(.N,1000)]),'C1_faltantes')
exportar(miss_var_summary(fin),'C1_auditoria')
bf <- get_iqr_bounds(fin$Monto); fin[,Monto:=pmin(pmax(Monto,bf[1]),bf[2])]
fs <- as.data.frame(fin[sample(.N,2000)]); fk <- VIM::kNN(fs,variable=c('Edad','Ingresos'),k=5,imp_var=FALSE)
exportar(data.table(etapa=c('Antes','Despues'),correlacion=c(cor(fs$Edad,fs$Ingresos,use='complete.obs'),cor(fk$Edad,fk$Ingresos))),'C1_correlacion')
# Crear fragmento LaTeX con resultados reales para el informe.
fmt <- function(x) formatC(x,digits=4,format='f')
med <- function(x) formatC(x,digits=2,format='f')
tex <- c('\\section{Resultados de ejecución}',sprintf('Se procesaron %d registros de sensores. Little: $p=%s$. Modelo logístico (temperatura): $p=%s$.',nrow(d),format(mc$p.value,scientific=TRUE,digits=4),format(coef(summary(fit))[2,4],scientific=TRUE,digits=4)),
 if(mc$p.value<.05) 'Se rechaza MCAR al nivel 0,05; esto no demuestra MAR frente a MNAR.' else 'No se rechaza MCAR al nivel 0,05; esto no demuestra MCAR.',
 sprintf('Se identificaron %d atípicos de PM2.5. Los límites MAD fueron %s y %s.',sum(flag),med(lim[1]),med(lim[2])),
 '\\begin{center}\\begin{tabular}{lrrr}\\toprule Método & Observados & Media & Mediana\\\\ \\midrule',
 vapply(seq_len(nrow(comparacion)),function(i) paste0(comparacion$metodo[i],' & ',comparacion$n[i],' & ',med(comparacion$media[i]),' & ',med(comparacion$mediana[i]),'\\\\'),character(1)), '\\bottomrule\\end{tabular}\\end{center}',
 sprintf('RMSE de MICE (promedio de cinco imputaciones): %s; RMSE de mediana: %s. Se ocultaron %d valores observados.',fmt(rmse(verdad,rowMeans(pred))),fmt(rmse(verdad,base)),length(idx)),
 if(rmse(verdad,rowMeans(pred))<rmse(verdad,base)) 'MICE obtuvo menor RMSE que la mediana en esta validación.' else 'MICE no obtuvo menor RMSE que la mediana en esta validación.')
writeLines(tex,'resultados/resultados.tex')
capture.output(sessionInfo(),file='resultados/sessionInfo.txt')
cat('Practica finalizada. Revise resultados/ y figuras/.\n')
