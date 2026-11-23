# Referências numéricas independentes para a suíte Python. R base, sem bibliotecas externas.
options(digits=15)
a <- c(2,4,7,10)
b <- c(1,3,3,5)
c <- c(7,8,9,12)
for (teste in list(t.test(a,b), t.test(c(a,NA),c(b,6),paired=TRUE), t.test(1:50))) {
  print(c(t=unname(teste$statistic), p=teste$p.value, inferior=teste$conf.int[1], superior=teste$conf.int[2]))
}
v <- c(a,b,c)
grupo <- factor(rep(LETTERS[1:3], each=4))
fit <- aov(v ~ grupo)
print(summary(fit))
print(TukeyHSD(fit)$grupo)
print(p.adjust(c(.001,.018,.04,.5),method="holm"))
print(p.adjust(c(.001,.018,.04,.5),method="BH"))
# Totais de dois dos três conglomerados, tamanhos populacionais 2, 3 e 4.
totais <- c(sum(1:2),sum(3:5))
estimativa <- 3/9*mean(totais)
erro <- 3/9*sqrt((1-2/3)*var(totais)/2)
print(estimativa+c(-1,1)*qt(.975,1)*erro)
