# ==============================================================================
# SCRIPT FINAL "A PROVA DE ERROS": VIGILÂNCIA SSA (SIM x SINAN x SINASC)
# Objetivo: Relatórios idênticos ao PDF e Análise por Bairros
# ==============================================================================

# 1. AMBIENTE E CONFIGURAÇÃO
if (!require("pacman")) install.packages("pacman")
pacman::p_load(tidyverse, fastLink, openxlsx, lubridate, stringi, fs, janitor)

limpar_texto <- function(x) {
  if (is.null(x) || all(is.na(x))) return(as.character(x))
  x %>% as.character() %>% toupper() %>% stri_trans_general("Latin-ASCII") %>%
    str_replace_all("[^A-Z ]", "") %>% str_squish()
}

caminho_final <- file.path(Sys.getenv("USERPROFILE"), "Documents", "VIGILANCIA_ESTRUTURADA_SIFILIS_SSA.xlsx")

# ==============================================================================
# 2. LEITURA E HIGIENIZAÇÃO SEGURA
# ==============================================================================
message("Lendo arquivos...")
l_csv <- function(file) read_csv2(file, locale = locale(encoding = "latin1")) %>% rename_all(toupper)

sim    <- l_csv("sim.csv")
scong  <- l_csv("sifilis_congenita.csv")
sgest  <- l_csv("sifilis_gestante.csv")
sinasc <- l_csv("sinasc.csv")

# Detector dinâmico de Estabelecimento (Segurança contra erro de coluna)
get_unid <- function(df) {
  cols <- names(df)
  if ("NOME_ESTAB" %in% cols) return(df$NOME_ESTAB)
  if ("ESTAB" %in% cols)      return(df$ESTAB)
  if ("CODESTAB" %in% cols)   return(as.character(df$CODESTAB))
  return("N/I")
}
sim$ESTAB_RELATORIO <- get_unid(sim)

# ==============================================================================
# 3. PREPARAÇÃO (USANDO IDs ÚNICOS PARA EVITAR ERROS DE JOIN)
# ==============================================================================
message("Preparando chaves numéricas...")

# SINAN CONGÊNITA (dfA)
scong_clean <- scong %>%
  mutate(
    PAC_L = limpar_texto(NM_PACIENT),
    MAE_L = limpar_texto(NM_MAE_PAC),
    DT_L  = as.numeric(format(parse_date_time(DT_NASC, c("dmY", "Ymd", "dmy")), "%Y%m%d")),
    ID_SCONG = row_number() # Nome Único
  ) %>%
  filter(!is.na(PAC_L) & !is.na(DT_L))

# SIM (dfB)
sim_clean <- sim %>%
  mutate(
    PAC_L = limpar_texto(NOME),
    MAE_L = limpar_texto(NOMEMAE),
    DT_L  = as.numeric(format(parse_date_time(DTNASC, c("dmY", "Ymd", "dmy")), "%Y%m%d")),
    ID_SIM = row_number() # Nome Único
  ) %>%
  filter(!is.na(PAC_L) & !is.na(DT_L))

# SINAN GESTANTE E SINASC (Cruzamento complementar)
sgest_clean  <- sgest %>% mutate(MAE_L = limpar_texto(NM_PACIENT), NU_NOT_GEST = NU_NOTIFIC)
sinasc_clean <- sinasc %>% mutate(MAE_L = limpar_texto(NOMEMAE), PAC_L = limpar_texto(NOMERNASC))

# ==============================================================================
# 4. PAREAMENTO PROBABILÍSTICO
# ==============================================================================
message("Iniciando fastLink...")
link_prob <- fastLink(
  dfA = scong_clean, dfB = sim_clean,
  varnames = c("PAC_L", "MAE_L", "DT_L"),
  stringdist.match = c("PAC_L", "MAE_L"),
  numeric.match = "DT_L", threshold.match = 0.85
)

# Cruzamento dos resultados preservando ID_SIM e ID_SCONG
base_casados <- getMatches(dfA = scong_clean, dfB = sim_clean, fl.out = link_prob)

# ==============================================================================
# 5. PRODUÇÃO DAS ABAS (IDÊNTICO AOS MODELOS DOS PDFs)
# ==============================================================================

# ABA 1: Informações do SIM (Réplica da imagem 1)
aba_info_sim <- sim_clean %>%
  left_join(base_casados %>% select(ID_SIM, NU_NOTIFIC), by = "ID_SIM") %>%
  mutate(STATUS = case_when(
    !is.na(NU_NOTIFIC) & str_detect(CAUSABAS, "^A50") ~ "ÓBITO_OK",
    !is.na(NU_NOTIFIC) ~ "ENCERRAR ÓBITO",
    TRUE ~ "NÃO LOCALIZADA"
  )) %>%
  select(NUMERODO, DTOBITO, NOME, NOMEMAE, DTNASC, NOME_ESTAB = ESTAB_RELATORIO, CAUSABAS, STATUS)

# ABA 2: Resposta Técnica (Réplica da imagem 3)
aba_area_tecnica <- base_casados %>%
  select(NOTIFICACAO_SINAN = NU_NOTIFIC, PACIENTE = NM_PACIENT, MAE = NM_MAE_PAC, DT_NASC_S = DT_NASC) %>%
  mutate(SITUACAO = "VINCULADO AO SIM", OBS_SUIS = "INVESTIGAR NO PRONTUÁRIO")

# ABA 3: PAREAMENTO SINASC (Full Cross)
# Aqui cruzamos quem nasceu com quem foi notificado (mãe ou criança)
aba_sinasc_cruzado <- sinasc_clean %>%
  select(NUMERODN, DTNASC, NOMERNASC, NOMEMAE, MAE_L, PAC_L) %>%
  left_join(sgest_clean %>% select(MAE_L, NU_NOT_GEST, DT_NOT_GEST = DT_DIAG), by = "MAE_L") %>%
  left_join(scong_clean %>% select(MAE_L, PAC_L, NU_NOT_CONG = NU_NOTIFIC), by = c("MAE_L", "PAC_L")) %>%
  mutate(RESULTADO_VIGILANCIA = case_when(
    !is.na(NU_NOT_CONG) ~ "CASO CONGÊNITO IDENTIFICADO",
    !is.na(NU_NOT_GEST) ~ "GESTANTE POSITIVA - MONITORAR CRIANÇA",
    TRUE ~ "SEM VÍNCULO NO SINAN"
  )) %>%
  distinct(NUMERODN, .keep_all = TRUE)

# ==============================================================================
# 6. ABAS DE ANÁLISE DESCRITIVA (DASHBOARDS SURPRESA)
# ==============================================================================

# Descritiva 1: Ranking por Bairro (Baseado na listagem que enviou)
# Nota: se houver campo de bairro, contabilizamos o risco por região
ana_desc_bairros <- scong_clean %>%
  group_by(NM_BAIRRO) %>%
  summarise(TOTAL_NOTIFICACOES = n(), .groups = "drop") %>%
  arrange(desc(TOTAL_NOTIFICACOES))

# Descritiva 2: Resumo Executivo
ana_desc_resumo <- data.frame(
  "Metrica_Salvador" = c("Casos de Congênita Cruzados com SIM", "Nascimentos Vinculados à Sífilis", "Captura Rede Cegonha (%)"),
  "Valor" = c(nrow(base_casados), sum(!is.na(aba_sinasc_cruzado$NU_NOT_GEST)), round((sum(!is.na(aba_sinasc_cruzado$NU_NOT_GEST))/nrow(sinasc_clean))*100, 2))
)

# ==============================================================================
# 7. EXPORTAÇÃO COMPLETA
# ==============================================================================
wb <- createWorkbook()
azulH  <- createStyle(fgFill = "#4F81BD", fontColour = "white", textDecoration = "bold", halign = "center")
verdeH <- createStyle(fgFill = "#E2EFDA", fontColour = "black", textDecoration = "bold")

addWorksheet(wb, "RESUMO_VIGILANCIA_SSA")
writeData(wb, "RESUMO_VIGILANCIA_SSA", ana_desc_resumo)

addWorksheet(wb, "INFORMAÇÕES_DO_SIM") # Réplica do Relatório
writeData(wb, "INFORMAÇÕES_DO_SIM", aba_info_sim)
addStyle(wb, "INFORMAÇÕES_DO_SIM", azulH, rows = 1, cols = 1:ncol(aba_info_sim), gridExpand = TRUE)

addWorksheet(wb, "RESPOSTA_AREA_TECNICA") # Réplica Área Técnica
writeData(wb, "RESPOSTA_AREA_TECNICA", aba_area_tecnica)
addStyle(wb, "RESPOSTA_AREA_TECNICA", verdeH, rows = 1, cols = 1:ncol(aba_area_tecnica), gridExpand = TRUE)

addWorksheet(wb, "PAREAMENTO_SINASC_FULL") # O cruzamento solicitado
writeData(wb, "PAREAMENTO_SINASC_FULL", aba_sinasc_cruzado)

addWorksheet(wb, "IMPACTO_POR_BAIRRO") # Surpresa descritiva
writeData(wb, "IMPACTO_POR_BAIRRO", ana_desc_bairros)

saveWorkbook(wb, caminho_final, overwrite = TRUE)

message("==============================================================")
message("CONCLUÍDO! O arquivo 'VIGILANCIA_ESTRUTURADA_SIFILIS_SSA.xlsx'")
message("contém o PAREAMENTO SINASC FULL na quarta aba.")
message("Caminho: Meus Documentos")
message("==============================================================")

