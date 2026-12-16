import scanpy as sc
import numpy as np
import giniclust3 as gc
import anndata
from datetime import datetime
import time

# GiniClust3安装在了sc环境中，所以需要先激活sc环境
# 列出DATASETS文件夹中的所有文件
import os
dataname = os.listdir("./DATASETS")
# 取dataname的第一个与第六个元素，不包括中间的
# dataname = dataname[0:6:5]

# 创建GiniClust3.csv文件，列分别为dataname，NMI，ARI，运行时间，文件中包括列名
with open('results/compare/GiniClust3/GiniClust3.csv', 'w') as f:
    f.write('dataname,NMI,ARI,run_time\n')
f.close()

# 循环读取DATASETS/dataname文件夹中count_matrix.csv文件
for i in dataname:
    # 获取当前日期和时间
    now = datetime.now()
    # 格式化为可读的字符串
    formatted_now = now.strftime('%Y-%m-%d %H:%M:%S')
    # 输出格式化后的当前日期和时间
    print(formatted_now)

    # 输出i
    print("Processing dataset:", i)

    # 拼接路径"./DATASETS/Pollen/count_matrix.csv"，i代替Pollen
    # print("./DATASETS/"+i+"/count_matrix.csv")
    adataRaw=sc.read_csv("./DATASETS/"+i+"/count_matrix.csv",first_column_names=True)

    start_time = time.time()

    # Format expression matrix
    ###example csv file is col:cells X row:genes. Skip this step if the input matrix is col:genes X row:cells
    adataSC=anndata.AnnData(X=adataRaw.X.T,obs=adataRaw.var,var=adataRaw.obs)
    
    # Filter expression matrix
    # sc.pp.filter_cells(adataRaw,min_genes=3)
    sc.pp.filter_genes(adataSC,min_cells=3)
    adataSC.shape

    # Normalization
    sc.pp.normalize_per_cell(adataSC, counts_per_cell_after=1e4)

    # Perform GiniIndexClust
    gc.gini.calGini(adataSC)
    # gc.gini.calGini(adataSC,min_gini_value='0.3') ###Calculate Gini Index
    # gc.gini.calGini(adataSC,selection='p_value',p_value=0.0001,min_gini_value=0.1)
    adataGini=gc.gini.clusterGini(adataSC,neighbors=3) ###Cluster based on Gini Index

    # Perform FanoFactorClust
    gc.fano.calFano(adataSC) ###Calculate Fano factor
    adataFano=gc.fano.clusterFano(adataSC) ###Cluster based on Fano factor

    # ConsensusClust
    consensusCluster={}
    consensusCluster['giniCluster']=np.array(adataSC.obs['rare'].values.tolist())
    consensusCluster['fanoCluster']=np.array(adataSC.obs['fano'].values.tolist())
    gc.consensus.generateMtilde(consensusCluster) ###Generate consensus matrix
    gc.consensus.clusterMtilde(consensusCluster) ###Cluster consensus matrix
    # np.savetxt("final.txt",consensusCluster['finalCluster'], delimiter="\t",fmt='%s')

    # 统计数量
    pred=consensusCluster['finalCluster']
    np.unique(pred,return_counts=True)

    # 读取csv文件
    import pandas as pd
    df = pd.read_csv('./DATASETS/'+i+'/label.csv', header=None, sep=',')
    # 取第二列为列表
    labels = df.iloc[:, 1].tolist()

    # 计算预测标签pred相比于真实标签labels的NMI和ARI指标
    from sklearn.metrics import normalized_mutual_info_score as nmi
    from sklearn.metrics import adjusted_rand_score as ari

    nmi_score = nmi(labels, pred)
    ari_score = ari(labels, pred)

    print("NMI score:", nmi_score)
    print("ARI score:", ari_score)

    # 统计运行时间，单位为秒
    
    end_time = time.time()
    run_time = end_time - start_time

    # 保存结果到GiniClust3.csv的末尾，列分别为dataname，NMI，ARI，文件中包括列名
    # 如果文件不存在则先创建文件，若文件存在则添加到最后一行
    with open('results/compare/GiniClust3/GiniClust3.csv', 'a') as f:
        f.write(i + ',' + str(nmi_score) + ',' + str(ari_score) + ',' + str(run_time) + '\n')
    f.close()

    # 保存pred到results/compare/GiniClust3/dataname_GiniClust3_pred.csv文件中
    np.savetxt('results/compare/GiniClust3/' + i + '_GiniClust3_pred.csv', pred, delimiter=',', fmt='%s')
    

# ===============================================================================
# import scanpy as sc
# import numpy as np
# import giniclust3 as gc
# import anndata

# i="Bach"
# print("Processing dataset:", i)
# # 查看当前目录
# print(os.getcwd())
# os.listdir('./DATASETS/Pollen/')
# adataRaw=sc.read_csv("./DATASETS/"+i+"/count_matrix.csv",first_column_names=True)