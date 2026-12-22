"""Explicit, typed scientific tool registry shared by forms, SSH and the agent."""
from __future__ import annotations

import importlib
import inspect
import json
from pathlib import Path
from functools import lru_cache
from typing import Any, get_type_hints, get_args, get_origin
from collections.abc import Callable

from pydantic import ConfigDict, TypeAdapter, create_model
from .json_data import jsonable

GROUPS = {'01':'项目配置','02':'结构输入','03':'体相工作流','04':'表面工作流',
          '05':'吸附构型','06':'表面对称性','07':'团簇','08':'作业管理','09':'结果分析'}
# id, group, label, module, function, effect. No dynamic imports from requests.
ROWS = [
 ('project_info','01','项目状态','web.operations','project_info','read'),
 ('config_read','01','查看计算配置','web.operations','config_read','read'),
 ('config_update','01','更新计算配置','web.operations','config_update','write'),
 ('profiles','01','VASP参数模板','web.operations','profiles','read'),
 ('records','01','工作流记录','workflows.jobs','list_recorded_jobs','read'),
 ('mp_status','02','MP密钥状态','workflows.mp','get_mp_api_status','read'),
 ('mp_library','02','结构库状态','workflows.mp','mp_library_status','read'),
 ('mp_plan','02','MP下载计划','workflows.mp','create_mp_download_plan','read'),
 ('mp_download','02','下载MP结构','workflows.mp','download_mp_poscars','write'),
 ('mp_import','02','导入MP结构','workflows.mp','import_mp_poscars_to_project','write'),
 ('mp_summary','02','汇总结构库','workflows.mp','summarize_downloaded_poscars','write'),
 ('bulk_analyze','03','分析晶格与对称性','workflows.bulk','analyze_poscars','write'),
 ('bulk_scan','03','对称性体相扫描','workflows.bulk','generate_symmetry_bulk_scan','write'),
 ('bulk_eos','03','EOS拟合与扫描分析','workflows.bulk','analyze_bulk_scan_results','write'),
 ('bulk_followup','03','追加晶格扫描点','workflows.bulk_followup','append_bulk_followup','write'),
 ('bulk_optimize','03','优化晶格参数','workflows.bulk','optimize_bulk_lattice_from_analysis','write'),
 ('bulk_refine','03','加密扫描点','workflows.bulk','generate_refinement_scan_points','write'),
 ('bulk_export','03','优化体相与参考库','workflows.bulk','export_optimized_bulk_to_inputs','write'),
 ('bulk_summary','03','体相记录汇总','workflows.bulk','summarize_bulk_workflow','write'),
 ('surface_analyze','04','分析表面输入','workflows.surface','analyze_surface_poscars','write'),
 ('surface_generate','04','生成表面slab','workflows.surface','generate_surface_slabs','write'),
 ('surface_summary','04','汇总表面构型','workflows.surface','summarize_generated_slabs','write'),
 ('surface_convergence','04','表面计算收敛检查','workflows.surface','analyze_generated_slab_vasp_results','write'),
 ('surface_slip','04','局域registry滑移','workflows.surface_slip','generate_surface_local_slip','write'),
 ('surface_boundary','04','C3边界构型搜索','workflows.surface_slip','generate_surface_registry_boundary_ensemble','write'),
 ('triangle_channels','04','压缩双三角形与三空带','workflows.surface_triangle_contraction','generate_surface_c3_triangle_contraction','write'),
 ('surface_release','04','准备全释放验证','workflows.surface_slip','prepare_surface_slip_full_release_validation','write'),
 ('ads_models','05','生成与编辑吸附模型','web.adsorption_models','generate_adsorption_models','write'),
 ('ads_single','05','单原子吸附','workflows.adsorption','generate_single_atom_adsorption','write'),
 ('ads_collective','05','等价位集体吸附','workflows.adsorption','generate_collective_adsorption','write'),
 ('ads_boundary','05','滑移边界吸附','workflows.adsorption','generate_boundary_aware_adsorption','write'),
 ('ads_boundary_batch','05','批量滑移边界吸附','workflows.adsorption_boundary_batch','generate_boundary_adsorption_batch','write'),
 ('ads_compressed','05','压缩三角形边界吸附','workflows.adsorption_compressed','generate_compressed_boundary_adsorption','write'),
 ('ads_compressed_batch','05','批量压缩边界吸附','workflows.adsorption_compressed','generate_compressed_adsorption_batch','write'),
 ('ads_dimer','05','双原子与二聚体吸附','workflows.adsorption','generate_two_atom_adsorption','write'),
 ('ads_embedding','05','层间嵌入','workflows.adsorption','generate_interlayer_embedding','write'),
 ('ads_summary','05','吸附结构汇总','workflows.adsorption','summarize_adsorption_outputs','write'),
 ('symmetry_analyze','06','检测壁纸群','workflows.symmetry','analyze_surface_wallpaper','write'),
 ('symmetry_asu','06','生成ASU','workflows.symmetry','build_asymmetric_unit_bundle','write'),
 ('symmetry_subgroup','06','同胞子群ASU','workflows.symmetry','build_same_cell_subgroup_bundle','write'),
 ('symmetry_seeds','06','ASU穷举种子','workflows.symmetry','generate_asu_exhaustive_search_seeds','write'),
 ('symmetry_ads','06','对称约束吸附','workflows.symmetry','generate_symmetry_adsorption_structures','write'),
 ('symmetry_grid','06','自由网格与参考片段吸附','workflows.symmetry','generate_asu_grid_adsorption_structures','write'),
 ('symmetry_summary','06','对称性输出汇总','workflows.symmetry','summarize_symmetry_outputs','write'),
 ('symmetry_records','06','对称性工作流记录','workflows.symmetry','list_surface_symmetry_records','read'),
 ('cluster_plan','07','团簇生成计划','workflows.cluster','generate_cluster_plan','read'),
 ('cluster_generate','07','生成团簇','workflows.cluster','generate_cluster_structures','write'),
 ('cluster_summary','07','团簇汇总','workflows.cluster','summarize_cluster_outputs','write'),
 ('queues','08','查询LSF队列与资源','web.jobs','queue_snapshot','read'),
 ('running_jobs','08','运行中的VASP任务','web.jobs','user_jobs','read'),
 ('job_hosts','08','LSF计算节点状态（bhosts）','web.jobs','host_status','read'),
 ('job_load','08','LSF节点负载（lsload）','web.jobs','cluster_load','read'),
 ('job_details','08','作业详情、历史与输出','web.jobs','job_details','read'),
 ('job_environment','08','检查服务器LSF环境','web.jobs','environment','read'),
 ('job_modules','08','查看可用VASP模块','workflows.jobs','query_available_vasp_modules','read'),
 ('job_discover','08','发现VASP计算目录','workflows.jobs','discover_vasp_submit_groups','read'),
 ('job_preview','08','计算输入与资源预览','workflows.jobs','preview_vasp_workdir','read'),
 ('job_prepare','08','准备LSF脚本','workflows.jobs','write_or_refresh_vasp_lsf','write'),
 ('job_refresh','08','刷新计算输入','workflows.jobs','refresh_vasp_workdir','write'),
 ('job_submit','08','提交单个VASP任务','workflows.jobs','submit_vasp_workdir','submit'),
 ('jobs_submit','08','批量提交VASP任务','workflows.jobs','submit_vasp_workdirs','submit'),
 ('jobs_failed','08','查找失败计算','workflows.jobs','find_failed_vasp_jobs','read'),
 ('jobs_resubmit','08','从CONTCAR重提交','workflows.jobs','resubmit_failed_jobs_from_contcar','submit'),
 ('jobs_kill','08','按ID终止LSF任务','workflows.jobs','kill_lsf_jobs','terminate'),
 ('jobs_kill_all','08','终止指定用户任务','workflows.jobs','kill_all_user_jobs','terminate'),
 ('results_summary','09','汇总OUTCAR能量','workflows.results','summarize_results','write'),
 ('result_inspect','09','检查VASP收敛与能量','workflows.results','inspect_vasp_result','read'),
 ('ads_energy','09','吸附能分析','workflows.results','analyze_adsorption_energies','write'),
 ('surface_energy','09','通用表面热力学','workflows.surface_thermodynamics','analyze_surface_thermodynamics','write'),
 ('binary_energy','09','元素引导表面热力学','workflows.binary_surface_thermodynamics','analyze_element_guided_surface','write'),
 ('energy_references','09','发现体相能量参考','workflows.binary_surface_thermodynamics','discover_energy_references','read'),
]
INDEX={row[0]:row for row in ROWS}
PAUSED_WEB_OPERATIONS = {'surface_slip', 'surface_boundary', 'triangle_channels', 'surface_release',
                         'ads_boundary', 'ads_boundary_batch', 'ads_compressed', 'ads_compressed_batch'}
LEGACY_ADSORPTION_OPERATIONS = {'ads_single', 'ads_collective', 'ads_dimer', 'ads_embedding'}
PAUSED_MESSAGE = '功能未完善，暂不提供使用。'
HIDDEN={'project','config','structure','progress_callback','progress','prepared_ensemble','prepared_batch','prepared_plan','return_prepared_plan','return_ensemble_object','supercell_resolver',
        'calculator','calculator_factory','calculator_kwargs','registry_calculator','calculator_registry',
        'pre_relax_calculator','pre_relax_calculator_factory'}
PATH_KEYS={'root','source','source_dir','poscar','surface_poscar','input_poscar','workdir','workdirs','sources','output_root',
 'clean_surface','clean_slab','candidate_workdirs','reference_poscars','bulk_poscar','bulk_reference','slab_poscar',
 'elemental_a','elemental_b','compound','reference_poscar','seed_root','bundle_dir','seed_dir','reference_directory',
 'output_dir','structure_path','bulk_dir','path','input_root','candidate_root','clean_workdir','bulk_workdir',
 'adsorbed_workdirs','reference_workdirs'}
PATH_KEYS.update({'candidate_dir','summary_root','archive_root','calculator_config','reference_fragment_poscars','clean_surface_workdir'})


def function(op):
    try: row=INDEX[op]
    except KeyError: raise ValueError('Unknown registered operation: '+op)
    return getattr(importlib.import_module('surface_workflow.'+row[3]),row[4])


@lru_cache(maxsize=128)
def model(op):
    fn=function(op); fields={}
    parents=[]
    if op=='triangle_channels':
        parents=[getattr(importlib.import_module('surface_workflow.workflows.surface_triangle_contraction'),'surface_c3_triangle_contraction_candidates')]
    if op in ('ads_compressed','ads_compressed_batch','ads_boundary_batch'):
        parents=[function('ads_boundary')]
    parameters={}
    for f in [*parents,fn]:
        hints=get_type_hints(f)
        for name,p in inspect.signature(f).parameters.items():parameters[name]=(p,hints.get(name,Any))
    if op.endswith('_batch'):
        parameters.pop('source',None)
    def callable_type(t):return t is Callable or get_origin(t) is Callable or any(callable_type(a) for a in get_args(t))
    for name,(p,annotation) in parameters.items():
        if name in HIDDEN or name.startswith('_') or p.kind in (p.VAR_POSITIONAL,p.VAR_KEYWORD): continue
        if callable_type(annotation):continue
        # All scientific dataclasses are validated recursively by Pydantic.
        default=... if p.default is p.empty else p.default
        fields[name]=(annotation,default)
    return create_model(op+'_parameters',__config__=ConfigDict(extra='forbid',arbitrary_types_allowed=True),**fields)


@lru_cache(maxsize=128)
def spec(op):
    row=INDEX[op];fn=function(op)
    schema=model(op).model_json_schema()
    return dict(id=op,group=row[1],label=row[2],effect=row[5],schema=schema,
                unavailable_reason=PAUSED_MESSAGE if op in PAUSED_WEB_OPERATIONS else None,
                show_in_menu=op not in LEGACY_ADSORPTION_OPERATIONS,
                description=(inspect.getdoc(fn) or row[2]).split('\n\n')[0],
                preview='preview_only' in schema.get('properties',{}),
                accepts_extra=any(p.kind==p.VAR_KEYWORD for p in inspect.signature(fn).parameters.values()),
                path_fields=sorted(PATH_KEYS & set(schema.get('properties',{}))))


def validate(op,values):
    if any(k.startswith('_') or k in HIDDEN or 'calculator' in k for k in values):
        raise ValueError('Internal/callback/calculator parameters cannot be supplied by web requests')
    return dict(model(op)(**values).__dict__)


def resolve_paths(values,project_root,allowed_roots):
    from .files import check_credential_directory
    roots=[Path(r).expanduser().resolve() for r in allowed_roots]
    def resolve(v,write=False):
        if v is None:return None
        if isinstance(v,(list,tuple)):return type(v)(resolve(x,write) for x in v)
        if not isinstance(v,(str,Path)):return v
        p=Path(v).expanduser();p=(Path(project_root)/p if not p.is_absolute() else p).resolve()
        check_credential_directory(p)
        permitted=[Path(project_root).resolve()] if write else roots
        if not any(p.is_relative_to(r) for r in permitted):raise ValueError('Path outside registered project/reference roots: '+str(p))
        return str(p)
    return {k:resolve(v,k in {'output_root','output_dir','summary_root'}) if k in PATH_KEYS or k.endswith(('_path','_poscar','_workdir')) else v for k,v in values.items()}
