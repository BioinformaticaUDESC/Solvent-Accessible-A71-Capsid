DADOS DAS FIGURAS DA V32
gerado por V140_exporta_figuras.py, somente leitura sobre os dados de origem
origem: /home/juan/repo_a71_limpo/data/benchmark/per_residue
registro de inclusao: /home/juan/repo_a71_limpo/data/benchmark/results/V94_inclusao.tsv
anotacao de virus: /home/juan/V126_anotacao_virus_receptor.tsv
teto fixo do cone: 106

tabela1_modelos_e_pareado.tsv
  Um registro por complexo (22).
  auc_*            AUC no complexo mantido de fora, com o modelo logistico ajustado
                   nos outros 21 (leave-one-complex-out). Cinco modelos: sasa,
                   radial, sasa_radial, cone, all3.
  sens_X_tNNN      sensibilidade do descritor X no complexo, com o limiar ajustado
  spec_X_tNNN      nos outros 21 para o alvo de sensibilidade 0.NN. Entre limiares
                   empatados em sensibilidade, usa-se o de maior especificidade.
  sens_X_fix106    cone: limiar fixo em 106, sem ajuste nenhum.
  spec_X_fix106    radial e sasa: limiar ajustado nos outros 21 para reproduzir a
                   sensibilidade AGREGADA do cone nesse teto (0.9604).
  Direcao de cada descritor decidida pelo sinal da AUC bruta agregada:
  sasa +1  radial +1  cone -1

tabela2_conjuncao.tsv
  Um registro por complexo. Cone isolado contra a conjuncao (cone baixo E sasa alto),
  nos tres alvos. Os dois limiares da conjuncao sao escolhidos nos outros 21 numa
  grade de 60 quantis por eixo, maximizando especificidade sujeito ao alvo.
  limiar_*_conj_*  limiares na escala ORIGINAL do descritor (ja desfeita a direcao).

tabela2b_removidos_sasa.tsv
  Os residuos que o cone admite e o piso de SASA remove, no alvo 0.95.
  Um registro por residuo. 'contato' e 1 para contato de receptor observado.

NAO INCLUIDOS
  re-docking    os campos pedidos nao estao gravados em TSV por nenhum script desta
                sessao; parte so foi impressa na tela.
  Parvoviridae  nao houve analise nova de Parvoviridae na V32.

tabela4_parvoviridae.tsv
  6 complexos de Parvoviridae (todos AAV): 6IHB, 6JCQ, 6JCS, 6NZ0, 7KPN, 7TI5.
  Familia lida do mmCIF com gemmi (todos os organismos de cada arquivo).
  ATENCAO: usa a coluna 'blocking' do pipeline V49, NAO 'cone_45_30'. As duas
  diferem em 1 residuo de 7026 no lado do limiar 106 (0.014%), medido nos 22
  complexos em comum. Utilizavel para regra de limiar, mas nao e a mesma coluna.
  retencao_106 = fracao dos contatos com blocking <= 106
  rejeicao_106 = fracao dos nao-contatos com blocking > 106
  auc_cone     = AUC de -blocking contra o rotulo in_footprint
